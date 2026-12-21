"""
Validation endpoints ported from the standalone VS project.

Per-residue validation annotations (local resolution, model quality, structure
coverage) and MolProbity-style outliers, read from the validation JSON files
and Phenix validation pickles stored on disk under VALIDATION_JSON_DIR
(/data/validation-json inside the container).

Sections:
  1. Local resolution / model quality JSON parsing
     (local equivalent of /ws/lrs/pdbAnnotFromMap/all/{pdb}/{chain}/)
  2. MolProbity outliers from the Phenix "validation_cryoem" pickle
     (local equivalent of /compute/molprobity/{pdb})
  3. Structure coverage and per-chain helpers
  4. API views (routed in api/urls.py)


1. Local resolution / model quality
-----------------------------------

Returned format (same as the pdbAnnotFromMap endpoint): a list with one entry
per algorithm that has data for the chain:

    {
        "chain": "A",
        "data": [{"begin": "41", "value": 5.37}, ...],
        "minVal": 3.76,
        "maxVal": 8.33,
        "algorithm": "monores",
        "algoType": "localResolution",
    }

File lookup, per algorithm:

  1. The entry summary EMD-xxxxx_<pdb>_bws_summary.json: its "tracks" object
     maps a key to the data file name (relative to the summary's folder):

         deepres  tracks["deepRes"]
         monores  tracks["monoRes"]
         blocres  tracks["blocRes"]
         fscq     tracks["FSCQ"]

  2. If there is no summary, the key is missing, or the file it names does not
     exist, fall back to the filename patterns (PDB id lowercase):

         deepres  XmippProtDeepRes_EMD-xxxxx_<pdb>.json   localResolution
         monores  XmippProtMonoRes_EMD-xxxxx_<pdb>.json   localResolution
         blocres  BsoftProtBlocres_EMD-xxxxx_<pdb>.json   localResolution
         mapq     emd_xxxxx_pdb_<pdb>_emv_mapq.json       modelQuality
         fscq     XmippProtValFit_EMD-xxxxx_<pdb>.json    modelQuality

     MapQ is not listed in the summary, so it always uses the pattern.

Note: values in the local files are not guaranteed to equal what the live
server returns; they come from whatever validation run produced the files.


2. MolProbity outliers
----------------------

Ramachandran phi/psi, rotamer and omega outliers read from the Phenix
"validation_cryoem" pickle produced by Scipion's PhenixProtRunValidationCryoEM,
returned in the same format as the 3DBionotes endpoint /compute/molprobity/{pdb}:

    {
        "status": "complete",
        "id": "8tqo",
        "rama":  [{"A": [{"begin": 744, "end": 744, "type": "rama", "description": "..."}], ...}],
        "omega": [{...}],
        "rota":  [{...}],
    }

Each of rama/omega/rota is a list with one {chain: [items]} dict per model.
Only outliers are returned, as the server does (run_molprobity.sh keeps
ramalyze/rotalyze OUTLIER lines and non-trans omegalyze lines).

Differences with the live endpoint:
  * begin/end are structure (author) residue numbers. The server maps them to
    UniProt numbering using the PDB-UniProt alignment and drops unmapped
    residues; that mapping is not available here.
  * The Phenix run may use a different Phenix version/model than the server,
    so the set of outliers can differ.

The pickle is a Python 2 (protocol 2) pickle of mmtbx/cctbx objects. It is read
with a restricted unpickler that replaces every class by an inert placeholder
that only stores its state: no code from the file is executed and Phenix/cctbx
does not need to be installed.

Pickle lookup in the data dir (recursive), for a PDB id <pdb>:
  1. A flat file named PhenixProtRunValidationCryoEM_EMD-*_<pdb>.pkl
  2. A Scipion project folder containing <pdb>.cif (or <pdb>.pdb) and
     Runs/*_PhenixProtRunValidationCryoEM/extra/validation_cryoem.pkl
     (the latest run, by run number, is used).
"""
import functools
import glob
import json
import os
import pickle
from collections import defaultdict
from typing import Optional

from rest_framework.response import Response
from rest_framework.views import APIView

from .dataPaths import PATH_DATA

VALIDATION_JSON_BASEDIR = "validation-json"
VALIDATION_JSON_DIR = os.path.join(PATH_DATA, VALIDATION_JSON_BASEDIR)
DATA_DIR = VALIDATION_JSON_DIR

LOCAL_RESOLUTION_MIN_VAL = 1.5


# ==========================================================================
# 1. Local resolution / model quality (pdbAnnotFromMap)
# ==========================================================================

SUMMARY_TEMPLATE = "EMD-*_{pdb}_bws_summary.json"

# (algorithm, algoType, summary "tracks" key or None, fallback filename glob).
# {pdb} is the lowercase PDB id.
ALGORITHMS = [
    ("deepres", "localResolution", "deepRes", "XmippProtDeepRes_EMD-*_{pdb}.json"),
    ("monores", "localResolution", "monoRes", "XmippProtMonoRes_EMD-*_{pdb}.json"),
    ("blocres", "localResolution", "blocRes", "BsoftProtBlocres_EMD-*_{pdb}.json"),
    ("mapq", "modelQuality", None, "emd_*_pdb_{pdb}_emv_mapq.json"),
    ("fscq", "modelQuality", "FSCQ", "XmippProtValFit_EMD-*_{pdb}.json"),
]


def _find_file(data_dir: str, template: str, pdb_id: str) -> Optional[str]:
    """Search data_dir (recursively) for the file; if several, take the last
    in sorted order (e.g. the most recent Scipion run)."""
    pattern = os.path.join(glob.escape(data_dir), "**", template.format(pdb=glob.escape(pdb_id)))
    matches = sorted(glob.glob(pattern, recursive=True))
    return matches[-1] if matches else None


def find_summary(pdb_id: str, data_dir: str = DATA_DIR) -> Optional[str]:
    """Path of the entry summary (EMD-xxxxx_<pdb>_bws_summary.json), or None."""
    return _find_file(data_dir, SUMMARY_TEMPLATE, pdb_id.lower())


def file_from_summary(pdb_id: str, key: str, data_dir: str = DATA_DIR) -> Optional[str]:
    """Data file that the summary declares for `key` in "tracks", or None if
    there is no summary, the key is missing/empty or the file does not exist.

    The name is resolved relative to the summary's folder and must stay inside
    it (no absolute paths or "..")."""
    summary_path = find_summary(pdb_id, data_dir)
    if summary_path is None:
        return None
    try:
        with open(summary_path) as fhand:
            tracks = json.load(fhand).get("tracks") or {}
    except (OSError, ValueError, AttributeError):
        return None
    name = tracks.get(key) if isinstance(tracks, dict) else None
    if not isinstance(name, str) or not name.strip():
        return None
    base = os.path.realpath(os.path.dirname(summary_path))
    path = os.path.realpath(os.path.join(base, name.strip()))
    if os.path.commonpath([base, path]) != base or not os.path.isfile(path):
        return None
    return path


def find_algorithm_file(algorithm: str, pdb_id: str, data_dir: str = DATA_DIR) -> Optional[str]:
    """Data file for an algorithm: summary first, then the filename pattern."""
    for name, _algo_type, summary_key, template in ALGORITHMS:
        if name != algorithm:
            continue
        if summary_key is not None:
            path = file_from_summary(pdb_id, summary_key, data_dir)
            if path is not None:
                return path
        return _find_file(data_dir, template, pdb_id.lower())
    raise ValueError(f"Unknown algorithm: {algorithm}")


def _chain_annotation(path, chain, algorithm, algo_type):
    with open(path) as fhand:
        data = json.load(fhand)
    for chain_data in data["chains"]:
        # some files pad names/numbers/values with spaces (e.g. MapQ: "A ", " 42", "  0.00")
        if str(chain_data["name"]).strip() != chain:
            continue
        residues = []
        values = []
        for residue in chain_data["seqData"]:
            value = float(residue["scoreValue"])
            begin = int(str(residue["resSeqNumber"]).strip())
            residues.append({"begin": str(begin), "value": value})
            values.append(value)
        if not residues:
            return None
        if algo_type == "localResolution":
            filtered = [v for v in values if v > LOCAL_RESOLUTION_MIN_VAL]
            min_val = min(filtered) if filtered else None
        else:
            min_val = min(values)
        return {
            "chain": chain,
            "data": residues,
            "minVal": min_val,
            "maxVal": max(values),
            "algorithm": algorithm,
            "algoType": algo_type,
        }
    return None


def get_algorithm_annotation(
    algorithm: str, pdb_id: str, chain: str, data_dir: str = DATA_DIR
) -> Optional[dict]:
    """Annotation entry of a single algorithm for a PDB chain, or None."""
    for name, algo_type, _summary_key, _template in ALGORITHMS:
        if name == algorithm:
            path = find_algorithm_file(name, pdb_id, data_dir)
            if path is None:
                return None
            return _chain_annotation(path, chain.strip(), name, algo_type)
    raise ValueError(f"Unknown algorithm: {algorithm}")


def get_deepres(pdb_id: str, chain: str, data_dir: str = DATA_DIR) -> Optional[dict]:
    """DeepRes local resolution per-residue entry for a PDB chain, or None."""
    return get_algorithm_annotation("deepres", pdb_id, chain, data_dir)


def get_monores(pdb_id: str, chain: str, data_dir: str = DATA_DIR) -> Optional[dict]:
    """MonoRes local resolution per-residue entry for a PDB chain, or None."""
    return get_algorithm_annotation("monores", pdb_id, chain, data_dir)


def get_blocres(pdb_id: str, chain: str, data_dir: str = DATA_DIR) -> Optional[dict]:
    """BlocRes local resolution per-residue entry for a PDB chain, or None."""
    return get_algorithm_annotation("blocres", pdb_id, chain, data_dir)


def get_mapq(pdb_id: str, chain: str, data_dir: str = DATA_DIR) -> Optional[dict]:
    """MapQ (Q-score) per-residue entry for a PDB chain, same format as one
    item of get_pdb_annot_from_map(). None if there is no MapQ data."""
    return get_algorithm_annotation("mapq", pdb_id, chain, data_dir)


def get_fscq(pdb_id: str, chain: str, data_dir: str = DATA_DIR) -> Optional[dict]:
    """FSC-Q per-residue entry for a PDB chain (from XmippProtValFit_*.json),
    same format as one item of get_pdb_annot_from_map(). None if no data."""
    return get_algorithm_annotation("fscq", pdb_id, chain, data_dir)


def get_pdb_annot_from_map(pdb_id: str, chain: str, data_dir: str = DATA_DIR) -> list:
    """Equivalent of /ws/lrs/pdbAnnotFromMap/all/{pdb}/{chain}/.

    Returns [] when no algorithm has data for that entry/chain (the endpoint
    answers 404 in that case).
    """
    response = []
    for algorithm, _algo_type, _summary_key, _template in ALGORITHMS:
        entry = get_algorithm_annotation(algorithm, pdb_id, chain, data_dir)
        if entry is not None:
            response.append(entry)
    return response


# ==========================================================================
# 2. MolProbity outliers (Phenix validation pickle)
# ==========================================================================

PHENIX_PREFIX = "PhenixProtRunValidationCryoEM"
PICKLE_NAME = "validation_cryoem.pkl"

# mmtbx.validation.ramalyze: ramachandran.res_type
RAMA_RES_TYPES = {
    0: "General",
    1: "Glycine",
    2: "Cis-proline",
    3: "Trans-proline",
    4: "Pre-proline",
    5: "Ile/Val",
}
# mmtbx.validation.ramalyze: ramachandran.rama_type
RAMA_EVALUATIONS = {0: "OUTLIER", 1: "Allowed", 2: "Favored"}
# mmtbx.validation.omegalyze: omega_result.res_type / omega_type
OMEGA_RES_TYPES = {0: "General", 1: "Proline"}
OMEGA_TYPES = {0: "Trans", 1: "Cis", 2: "Twisted"}


class _Placeholder:
    """Inert stand-in for any class referenced by the pickle."""

    _qualname = "?"

    def __init__(self, *args, **kwargs):
        self._args = args

    def __setstate__(self, state):
        # protocol 2 objects with __slots__ pickle as (dict_or_None, slots_dict)
        if (
            isinstance(state, tuple)
            and len(state) == 2
            and all(part is None or isinstance(part, dict) for part in state)
        ):
            for part in state:
                if part:
                    self.__dict__.update(part)
        elif isinstance(state, dict):
            self.__dict__.update(state)
        else:
            self._state = state

    def __repr__(self):
        return "<%s>" % self._qualname


def _empty_dict(*_args, **_kwargs):
    return {}


class _SafeUnpickler(pickle.Unpickler):
    _cache = {}

    def find_class(self, module, name):
        # never hand back a real callable from the file's point of view
        if module == "collections" and name in ("defaultdict", "OrderedDict", "Counter"):
            return _empty_dict
        key = "%s.%s" % (module, name)
        if key not in self._cache:
            self._cache[key] = type(
                "Placeholder_" + key.replace(".", "_"),
                (_Placeholder,),
                {"_qualname": key},
            )
        return self._cache[key]


@functools.lru_cache(maxsize=8)
def _load_pickle(path: str, _mtime: float):
    with open(path, "rb") as fhand:
        return _SafeUnpickler(fhand, encoding="latin1").load()


def load_phenix_validation(path: str):
    """Load a validation_cryoem.pkl safely (cached by path + mtime)."""
    return _load_pickle(os.path.abspath(path), os.path.getmtime(path))


def _run_number(path: str) -> int:
    run_dir = os.path.basename(os.path.dirname(os.path.dirname(path)))
    prefix = run_dir.split("_", 1)[0]
    return int(prefix) if prefix.isdigit() else -1


def find_phenix_pickle(pdb_id: str, data_dir: str = DATA_DIR) -> Optional[str]:
    pdb_id = pdb_id.lower()
    root = glob.escape(data_dir)

    flat = sorted(glob.glob(
        os.path.join(root, "**", "%s_EMD-*_%s.pkl" % (PHENIX_PREFIX, glob.escape(pdb_id))),
        recursive=True,
    ))
    if flat:
        return flat[-1]

    candidates = []
    for model_file in ("%s.cif" % pdb_id, "%s.pdb" % pdb_id):
        for found in glob.glob(os.path.join(root, "**", glob.escape(model_file)), recursive=True):
            project = os.path.dirname(found)
            candidates.extend(glob.glob(os.path.join(
                glob.escape(project), "Runs", "*_%s" % PHENIX_PREFIX, "extra", PICKLE_NAME,
            )))
    if not candidates:
        return None
    return max(set(candidates), key=lambda p: (_run_number(p), p))


def _geometry(pdb_id: str, data_dir: str):
    path = find_phenix_pickle(pdb_id, data_dir)
    if path is None:
        return None
    return load_phenix_validation(path).model.geometry


def _group_by_model(results, to_item, keep, chain: Optional[str]):
    """[{chain: [items]}] with one dict per model, in model order."""
    models = {}
    for result in results:
        if chain is not None and result.chain_id.strip() != chain:
            continue
        chains = models.setdefault(result.model_id, defaultdict(list))
        chains.setdefault(result.chain_id.strip(), [])  # chain present even with no outliers
        if keep(result):
            chains[result.chain_id.strip()].append(to_item(result))
    return [dict(chains) for chains in models.values()]


def _resseq(result) -> int:
    return int(str(result.resseq).strip())


def _rama_item(r) -> dict:
    res = _resseq(r)
    description = (
        "%s (%.2f%%) Type: %s<br/>Structure residue: %d"
        "<br/>&#966; = %.2f&deg; &#968; = %.2f&deg;"
        % (
            RAMA_EVALUATIONS.get(r.rama_type, str(r.rama_type)),
            r.score,
            RAMA_RES_TYPES.get(r.res_type, str(r.res_type)),
            res,
            r.phi,
            r.psi,
        )
    )
    return {"begin": res, "end": res, "type": "rama", "description": description}


def _rota_item(r) -> dict:
    res = _resseq(r)
    chis = ", ".join("%.1f&deg;" % chi for chi in r.chi_angles if chi is not None)
    description = "%s (%.1f%%)<br/>Structure residue: %d<br/>&chi; = %s" % (
        r.evaluation, r.score, res, chis,
    )
    return {"begin": res, "end": res, "type": "rota", "description": description}


def _omega_item(r) -> dict:
    res = _resseq(r)
    description = "Type: %s, %s<br/>Structure residue: %d<br/>&omega; = %.2f&deg;" % (
        OMEGA_RES_TYPES.get(r.res_type, str(r.res_type)),
        OMEGA_TYPES.get(r.omega_type, str(r.omega_type)),
        res,
        r.omega,
    )
    return {"begin": res, "end": res, "type": "omega", "description": description}


def get_rama_outliers(
    pdb_id: str, chain: Optional[str] = None, data_dir: str = DATA_DIR
) -> Optional[list]:
    """Ramachandran (phi/psi) outliers, as the "rama" field of
    /compute/molprobity. None if there is no Phenix validation for the entry."""
    geometry = _geometry(pdb_id, data_dir)
    if geometry is None:
        return None
    return _group_by_model(
        geometry.ramachandran.ramalyze.results,
        _rama_item,
        lambda r: r.outlier,
        chain,
    )


def get_rotamer_outliers(
    pdb_id: str, chain: Optional[str] = None, data_dir: str = DATA_DIR
) -> Optional[list]:
    """Rotamer outliers, as the "rota" field of /compute/molprobity.
    None if there is no Phenix validation for the entry."""
    geometry = _geometry(pdb_id, data_dir)
    if geometry is None:
        return None
    return _group_by_model(
        geometry.rotamer.rotalyze.results,
        _rota_item,
        lambda r: r.outlier,
        chain,
    )


def get_omega_outliers(
    pdb_id: str, chain: Optional[str] = None, data_dir: str = DATA_DIR
) -> Optional[list]:
    """Non-trans (cis / twisted) peptide bonds, as the "omega" field of
    /compute/molprobity. None if there is no Phenix validation for the entry."""
    geometry = _geometry(pdb_id, data_dir)
    if geometry is None:
        return None
    return _group_by_model(
        geometry.omega.omegalyze.results,
        _omega_item,
        lambda r: r.is_nontrans,
        chain,
    )


def get_molprobity(
    pdb_id: str, chain: Optional[str] = None, data_dir: str = DATA_DIR
) -> Optional[dict]:
    """Equivalent of /compute/molprobity/{pdb}. None if there is no Phenix
    validation for the entry."""
    if find_phenix_pickle(pdb_id, data_dir) is None:
        return None
    return {
        "status": "complete",
        "id": pdb_id.lower(),
        "rama": get_rama_outliers(pdb_id, chain, data_dir),
        "omega": get_omega_outliers(pdb_id, chain, data_dir),
        "rota": get_rotamer_outliers(pdb_id, chain, data_dir),
    }


# ==========================================================================
# 3. Structure coverage and per-chain helpers
# ==========================================================================

# Local resolution algorithms returned by the allres/locres endpoints
LOCAL_RESOLUTION_ALGORITHMS = ["deepres", "monores", "blocres"]


def find_valfit(pdb_id: str, data_dir: str = DATA_DIR) -> Optional[str]:
    """XmippProtValFit (FSC-Q) file of the entry: summary first, then the
    filename pattern (same lookup as the per-algorithm endpoints)."""
    return find_algorithm_file("fscq", pdb_id, data_dir)


def get_chain_sections(path: str, chain: str) -> dict:
    """Contiguous residue ranges of a chain: {"Structure coverage": [{start, end}]}.
    None as value if the chain is not in the file."""
    with open(path) as fhand:
        data = json.load(fhand)
    chain = chain.strip()
    sections = None
    for chain_data in data["chains"]:
        # some files pad names/numbers with spaces (e.g. MapQ: "A ", " 42")
        if str(chain_data["name"]).strip() != chain:
            continue
        sections = []
        start = prev = None
        for residue in chain_data["seqData"]:
            number = int(str(residue["resSeqNumber"]).strip())
            if prev is not None and number != prev + 1:
                sections.append({"start": start, "end": prev})
                start = number
            elif prev is None:
                start = number
            prev = number
        if start is not None:
            sections.append({"start": start, "end": prev})
        break
    return {"Structure coverage": sections}


def get_local_resolution(pdb_id: str, chain: str, data_dir: str = DATA_DIR) -> list:
    """deepres/monores/blocres entries for a PDB chain ([] if none has data)."""
    response = []
    for algorithm in LOCAL_RESOLUTION_ALGORITHMS:
        entry = get_algorithm_annotation(algorithm, pdb_id, chain, data_dir)
        if entry is not None:
            response.append(entry)
    return response


# ==========================================================================
# 4. API views
# ==========================================================================

def _not_found(pdb_id):
    return Response({"request": pdb_id, "detail": "Entry Not Found"}, status=404)


class CoverageViewSet(APIView):
    """Structure coverage sections of a PDB chain (`pdbId` = PDB id + chain)"""

    def get(self, request, pdbId):
        pdb_id: str = pdbId[:-1]
        chain: str = pdbId[-1]
        filename = find_valfit(pdb_id, DATA_DIR)
        if filename is None:
            return Response({"Structure coverage": None})
        return Response(get_chain_sections(filename, chain))


class MolprobityView(APIView):
    """Local equivalent of /compute/molprobity/{pdb}: Ramachandran, rotamer
    and omega outliers from the Phenix validation pickle"""

    def get(self, request, pdbId):
        data = get_molprobity(pdbId, data_dir=DATA_DIR)
        if data is None:
            return _not_found(pdbId)
        return Response(data)


class AllRes(APIView):
    """Local resolution annotations (deepres, monores, blocres) for a PDB chain"""

    def get(self, request, pdbId, chain):
        response_data = get_local_resolution(pdbId, chain, DATA_DIR)
        if not response_data:
            return _not_found(pdbId)
        return Response(response_data)


class PdbAnnotFromMap(APIView):
    """Local equivalent of /ws/lrs/pdbAnnotFromMap/all/{pdb}/{chain}/"""

    def get(self, request, pdbId, chain):
        response_data = get_pdb_annot_from_map(pdbId, chain, DATA_DIR)
        if not response_data:
            return _not_found(pdbId)
        return Response(response_data)


class SingleAlgorithmView(APIView):
    """Per-residue annotations of one algorithm for a PDB chain.
    Subclasses set `getter` to one of the get_<algorithm> functions."""

    getter = None

    def get(self, request, pdbId, chain):
        entry = type(self).getter(pdbId, chain, DATA_DIR)
        if entry is None:
            return _not_found(pdbId)
        return Response(entry)


class DeepResView(SingleAlgorithmView):
    """DeepRes local resolution per-residue annotations for a PDB chain"""

    getter = get_deepres


class MonoResView(SingleAlgorithmView):
    """MonoRes local resolution per-residue annotations for a PDB chain"""

    getter = get_monores


class BlocResView(SingleAlgorithmView):
    """BlocRes local resolution per-residue annotations for a PDB chain"""

    getter = get_blocres


class MapQView(SingleAlgorithmView):
    """MapQ (Q-score) per-residue annotations for a PDB chain"""

    getter = get_mapq


class FscQView(SingleAlgorithmView):
    """FSC-Q per-residue annotations for a PDB chain"""

    getter = get_fscq

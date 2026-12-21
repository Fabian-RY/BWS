from django.urls import include, path, re_path
from rest_framework.routers import DefaultRouter
from api import views
from api import validation_json_parser as vjp
from django.conf import settings
import debug_toolbar

router = DefaultRouter()
router.register(r"topics", views.TopicViewSet)
router.register(r"topicStructures", views.StructureToTopicViewSet)
router.register(r"refinedModelSources", views.RefinedModelSourceViewSet)
router.register(r"refinedModelMethods", views.RefinedModelMethodViewSet)
router.register(r"refinedModels", views.RefinedModelViewSet)
router.register(r"sampleEntities", views.SampleEntitySet)
router.register(r"ligands", views.LigandEntityViewSet)
router.register(r"pdbligands", views.PdbLigandViewSet)
router.register(r"modelentities", views.ModelEntityViewSet)


urlpatterns = [
    path("", include(router.urls)),
    path('complete/search', views.AutocompleteAPIView.as_view()),
    # Get version
    re_path(r"^version/$", views.GetApiVersion.as_view()),
    # EM Validation annotations for 3DBionotes - Protvista
    re_path(
        r"^pdbAnnotFromMap/all/(?P<pdb_id>\d\w{3})/(?P<chain_id>\w{1})/?(?P<modified_model>(pdb-redo|isolde))?/$",
        views.PdbEntryAllAnnFromMapView.as_view(),
    ),
    # PDB Entry related end-points
    # get a list of all PDB entries in the DB
    re_path(r"^pdbentry/$", views.PdbEntryViewSet.as_view({"get": "list"})),
    # get a PDB Entry by pdb_id
    re_path(
        r"^pdbentry/(?P<pk>\d[a-zA-Z]\w{2})/$",
        views.PdbEntryViewSet.as_view({"get": "retrieve"}),
    ),
    re_path(
        r"^pdbentry/(?P<pdb_id>\d[a-zA-Z]\w{2})/ligands/$",
        views.LigandsSectionViewSet.as_view({"get": "list"}),
    ),
    re_path(
        r"^pdbentry/(?P<pdb_id>\d[a-zA-Z]\w{2})/entities/$",
        views.EntitiesSectionViewSet.as_view({"get": "list"}),
    ),
    # EM Validation annotations statistics
    re_path(r"^emv/$", views.EmvDataView.as_view()),
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/$",
        views.EmvDataByIDView.as_view(),
    ),
    re_path(
        r"^emv/(?P<method>(stats|deepres|monores|blocres|mapq|fscq|daq))/$",
        views.EmvDataByMethodView.as_view(),
    ),
    # DAQ scores
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/daq/$",
        views.EmvDataByIdDaqView.as_view(),
    ),
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/daq/(?P<fileformat>(json|pdb|mmcif))/$",
        views.EmvDataByIdDaqView.as_view(),
    ),
    # TODO: add end-point for getting different versions
    # re_path(r'^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/daq/(?P<version>)/$',
    #  views.EmvDataByIdDaqView.as_view()),
    # re_path(r'^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/daq/(?P<version>)/(?P<fileformat>(json|pdb))/$',
    #  views.EmvDataByIdDaqView.as_view()),
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/(?P<method>(stats|deepres|monores|blocres|mapq|fscq))/(?P<fileformat>(json|pdb|mmcif))/$",
        views.EmvSourceDataByIdMethodView.as_view(),
    ),
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/(?P<method>(stats|deepres|monores|blocres|mapq|fscq))/$",
        views.EmvDataByIdMethodView.as_view(),
    ),
    # Average Q-score and estimated resolution
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/mapq/averages/$",
        views.EmvMapQDataAveragesView.as_view(),
    ),
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/localresolution/consensus/$",
        views.EmvDataLocalresConsensus.as_view(),
    ),
    re_path(
        r"^emv/(?P<db_id>(\d[a-zA-Z]\w{2}|[EMD]*[emd]*-\d{4,5}))/localresolution/rank/$",
        views.EmvDataLocalresRank.as_view(),
    ),
    # Ontology related endpoints
    re_path(r"^ontologies/$", views.OntologyViewSet.as_view({"get": "list"})),
    re_path(r"^ontologies/terms/$",
            views.AllOntologyTermViewSet.as_view({"get": "list"})),
    re_path(
        r"^ontologies/terms/(?P<term_id>\w[a-zA-Z]*_\d*)/$",
        views.AllOntologyTermViewSet.as_view({"get": "list"}),
    ),
    re_path(
        r"^ontologies/(?P<pk>\w[a-zA-Z]*)/$",
        views.OntologyViewSet.as_view({"get": "retrieve"}),
    ),
    re_path(
        r"^ontologies/(?P<ont_id>\w[a-zA-Z]*)/terms/$",
        views.OntologyTermViewSet.as_view({"get": "list"}),
    ),
    re_path(
        r"^ontologies/(?P<ont_id>\w[a-zA-Z]*)/terms/(?P<term_id>\w[a-zA-Z]*_\d*)$",
        views.OntologyTermViewSet.as_view({"get": "list"}),
    ),
    # Organisms related endpoint
    re_path(r"^organisms/$", views.OrganismViewSet.as_view({"get": "list"})),
    re_path(
        r"^organisms/(?P<ncbi_taxonomy_id>\d*)/$",
        views.OrganismViewSet.as_view({"get": "list"}),
    ),
    # NMR annotations end-points
    re_path(r"^nmr/$", views.NMRViewSet.as_view({"get": "list"})),
    re_path(r"^nmr/source/$", views.NMRSourceViewSet.as_view({"get": "list"})),
    re_path(r"^nmr/targets/$", views.NMRTargetsViewSet.as_view()),
    re_path(
        r"^nmr/targets/(?P<uniprot_id>[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})/$",
        views.NMRTargetsViewSet.as_view(),
    ),
    re_path(
        r"^nmr/(?P<uniprot_id>[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})/$",
        views.NMRViewSet.as_view({"get": "list"}),
    ),
    re_path(
        r"^nmr/(?P<uniprot_id>[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})/(?P<dataType>(binding|notbinding|docking))/$",
        views.NMRViewSet.as_view({"get": "list"}),
    ),
    re_path(
        r"^nmr/(?P<uniprot_id>[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})/(?P<dataType>(binding|notbinding|docking))/(?P<ligand_id>[0-9A-Z\-]+)/$",
        views.NMRViewSet.as_view({"get": "list"}),
    ),
    re_path(
        r"^nmr/(?P<pdb_id>\d[a-zA-Z]\w{2})/$",
        views.NMRViewSetByPDB.as_view({"get": "list"}),
    ),
    # Validation endpoints from local validation JSON files (ported from VS project)
    path("VS/coverage/<str:pdbId>", vjp.CoverageViewSet.as_view()),
    path("VS/molprobity/<str:pdbId>", vjp.MolprobityView.as_view()),
    path("VS/allres/<str:pdbId>/<str:chain>", vjp.AllRes.as_view()),
    path("VS/locres/<str:pdbId>/<str:chain>", vjp.AllRes.as_view()),
    re_path(r"^VS/all/(?P<pdbId>[^/]+)/(?P<chain>[^/]+)/?$", vjp.PdbAnnotFromMap.as_view()),
    re_path(r"^VS/deepres/(?P<pdbId>[^/]+)/(?P<chain>[^/]+)/?$", vjp.DeepResView.as_view()),
    re_path(r"^VS/monores/(?P<pdbId>[^/]+)/(?P<chain>[^/]+)/?$", vjp.MonoResView.as_view()),
    re_path(r"^VS/blocres/(?P<pdbId>[^/]+)/(?P<chain>[^/]+)/?$", vjp.BlocResView.as_view()),
    re_path(r"^VS/fscq/(?P<pdbId>[^/]+)/(?P<chain>[^/]+)/?$", vjp.FscQView.as_view()),
    re_path(r"^VS/mapq/(?P<pdbId>[^/]+)/(?P<chain>[^/]+)/?$", vjp.MapQView.as_view()),
]


if settings.DEBUG:
    urlpatterns += path('__debug__/', include(debug_toolbar.urls)),
    SHOW_TOOLBAR_CALLBACK = True

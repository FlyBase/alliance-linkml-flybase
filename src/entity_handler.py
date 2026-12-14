"""Module:: entity_handler.

Synopsis:
    A generic data handler for FlyBase first class entities that have a FlyBase
    curie and, typically, a web report; this handler is not designed to handle
    complex annotations (e.g., disease, phenotype).

Author(s):
    Gil dos Santos dossantos@morgan.harvard.edu

"""

import re
from logging import Logger
from sqlalchemy.orm import aliased
from harvdev_utils.char_conversions import sub_sup_sgml_to_html, sub_sup_to_sgml, clean_free_text
from harvdev_utils.reporting import (
    Cv, Cvterm, Db, Dbxref, CellLine, CellLineCvterm, CellLineCvtermprop, CellLineDbxref,
    CellLineprop, CellLinepropPub, CellLinePub, CellLineRelationship, CellLineSynonym,
    Feature, FeatureCvterm, FeatureCvtermprop, FeatureDbxref, Featureprop, FeaturepropPub,
    FeaturePub, FeatureRelationship, FeatureRelationshipPub, FeatureRelationshipprop,
    FeatureRelationshippropPub, FeatureSynonym,
    Genotype, GenotypeCvterm, GenotypeCvtermprop, GenotypeDbxref, Genotypeprop, GenotypepropPub,
    GenotypePub, GenotypeSynonym,
    Grp, GrpCvterm, GrpDbxref, Grpprop, GrppropPub, GrpPub, GrpRelationship, GrpRelationshipPub,
    GrpSynonym,
    Humanhealth, HumanhealthCvterm, HumanhealthCvtermprop, HumanhealthDbxref, Humanhealthprop,
    HumanhealthpropPub, HumanhealthPub, HumanhealthRelationship, HumanhealthRelationshipPub,
    HumanhealthSynonym,
    Library, LibraryCvterm, LibraryCvtermprop, LibraryDbxref, Libraryprop, LibrarypropPub,
    LibraryPub, LibraryRelationship, LibraryRelationshipPub, LibrarySynonym,
    Strain, StrainCvterm, StrainCvtermprop, StrainDbxref, Strainprop, StrainpropPub, StrainPub,
    StrainRelationship, StrainRelationshipPub, StrainSynonym
)
import agr_datatypes
import fb_datatypes
from handler import DataHandler

# FTA-244: chado synonym types left out of the Alliance export for every data class. Decided by Steven
# (FTA-244, 2026-08-19 and 2026-09-02, Gillian agreeing 2026-09-01): "nickname" synonyms are an internal
# curation aid, and where a nickname is a real alternative name it is also curated as an ordinary synonym.
# Filtering is on the chado type, not on the LinkML name type: "nickname" and "synonym" both map to
# "unspecified", and dropping that would also drop every ordinary chado synonym.
EXCLUDED_SYNONYM_TYPES = ('nickname',)


class PrimaryEntityHandler(DataHandler):
    """A generic data handler for that gets FlyBase data for first class entities.

    This object handles only primary FlyBase entities, things that have a FB
    curie and, typically, web reports. These entities typically have props and
    CV term associations, and they are the subjects of relationships and
    annotations (e.g., feature_relationship, phenstatement).

    """
    def __init__(self, log: Logger, testing: bool):
        """Create the generic PrimaryEntityHandler object."""
        super().__init__(log, testing)
        self.ignore_list = []
        # Will be an FBal-feature_id-keyed dict of the feature_id of the feature that
        # represents that allele at the Alliance; see build_allele_replacement_lookup().
        self.allele_replacement_lookup = {}
        self.internal_note_clean_failures = []    # FTA-211/FTA-221: note props whose text could not be cleaned.

    def clean_note_free_text(self, fb_id, raw_value, prop_type=None, prop_id=None):
        """Clean note free text, tolerating NULL values and unknown SGML entities (FTA-211, FTA-221).

        Two ways the raw featureprop value breaks clean_free_text():
          - FTA-221: chado allows featureprop.value to be NULL, and clean_free_text() calls
            .replace() on it, raising AttributeError on None.
          - FTA-211: clean_free_text() raises KeyError on any &word; token not in harvdev_utils'
            Greek dict (e.g. the junk "&3;").
        Either way, record the offender for the diagnostic report rather than aborting the export.
        Returns None for a value with no usable text, so callers can skip it.

        Args:
            fb_id (str): The FB curie of the entity owning the prop, e.g. "FB:FBal0050505".
            raw_value: The raw prop value, which may be None.
            prop_type (str): The cvterm.name of the prop, so curators know which field to fix.
            prop_id (int): The prop table primary key, to pin down which row when the value is
                blank and there is therefore no text to identify it by.

        NB - raw_value is coerced to a string in the failure record, because
        curation_tsv.write_note_clean_failures_tsv() calls .replace() on it.
        """
        def record(raw, error):
            self.internal_note_clean_failures.append({
                'fb_id': fb_id,
                'prop_type': prop_type if prop_type is not None else '',
                'prop_id': prop_id if prop_id is not None else '',
                'raw_value': raw,
                'error': error,
            })
        if raw_value is None:
            record('', 'prop value is NULL; note skipped')
            return None
        if not str(raw_value).strip():
            record('', 'prop value is blank/whitespace-only; note skipped')
            return None
        try:
            return clean_free_text(raw_value)
        except Exception as error:
            record(str(raw_value), str(error))
            return raw_value

    # Conversion of FB datatype to "page_area".
    page_area_conversion = {
        'aberration': 'allele',
        'balancer': 'allele',
        'insertion': 'allele',
        'genotype': 'homepage',
        'split system combination': 'homepage',
        'grp': 'functional_gene_set',
        'str': 'sequence_targeting_reagent',
        'gene_seqfeat': 'gene',    # FTA-284: FBsf features exported as Alliance Gene.
    }

    # Mappings of main data types to chado tables with associated data
    # like cvterms, props, synonyms, etc.
    chado_tables = {
        'main_table': {
            'cell_line': CellLine,
            'feature': Feature,
            'genotype': Genotype,
            'grp': Grp,
            'humanhealth': Humanhealth,
            'library': Library,
            'strain': Strain,
        },
        'pubs': {
            'cell_line': CellLinePub,
            'feature': FeaturePub,
            'genotype': GenotypePub,
            'grp': GrpPub,
            'humanhealth': HumanhealthPub,
            'library': LibraryPub,
            'strain': StrainPub,
        },
        'synonyms': {
            'cell_line': CellLineSynonym,
            'feature': FeatureSynonym,
            'genotype': GenotypeSynonym,
            'grp': GrpSynonym,
            'humanhealth': HumanhealthSynonym,
            'library': LibrarySynonym,
            'strain': StrainSynonym,
        },
        'dbxrefs': {
            'cell_line': CellLineDbxref,
            'feature': FeatureDbxref,
            'genotype': GenotypeDbxref,
            'grp': GrpDbxref,
            'humanhealth': HumanhealthDbxref,
            'library': LibraryDbxref,
            'strain': StrainDbxref,
        },
        'props': {
            'cell_line': CellLineprop,
            'feature': Featureprop,
            'genotype': Genotypeprop,
            'grp': Grpprop,
            'humanhealth': Humanhealthprop,
            'library': Libraryprop,
            'strain': Strainprop,
        },
        'prop_pubs': {
            'cell_line': CellLinepropPub,
            'feature': FeaturepropPub,
            'genotype': GenotypepropPub,
            'grp': GrppropPub,
            'humanhealth': HumanhealthpropPub,
            'library': LibrarypropPub,
            'strain': StrainpropPub,
        },
        'cvterms': {
            'cell_line': CellLineCvterm,
            'feature': FeatureCvterm,
            'genotype': GenotypeCvterm,
            'grp': GrpCvterm,
            'humanhealth': HumanhealthCvterm,
            'library': LibraryCvterm,
            'strain': StrainCvterm,
        },
        'cvtermprops': {
            'cell_line': CellLineCvtermprop,
            'feature': FeatureCvtermprop,
            'genotype': GenotypeCvtermprop,
            'grp': None,
            'humanhealth': HumanhealthCvtermprop,
            'library': LibraryCvtermprop,
            'strain': StrainCvtermprop,
        },
        'relationships': {
            'cell_line': CellLineRelationship,
            'feature': FeatureRelationship,
            'genotype': None,
            'grp': GrpRelationship,
            'humanhealth': HumanhealthRelationship,
            'library': LibraryRelationship,
            'strain': StrainRelationship,
        },
        'relationship_pubs': {
            'cell_line': None,
            'feature': FeatureRelationshipPub,
            'genotype': None,
            'grp': GrpRelationshipPub,
            'humanhealth': HumanhealthRelationshipPub,
            'library': LibraryRelationshipPub,
            'strain': StrainRelationshipPub,
        },
    }

    # Add methods to be run by get_general_data() below.
    def build_allele_replacement_lookup(self, session):
        """Build a lookup of features that represent alleles at the Alliance in place of the alleles themselves.

        Some FBal alleles are represented at the Alliance by a related FBti insertion rather than
        by the allele itself: the allele handler merges such an allele into the insertion, exporting
        the insertion in its place (with the FBal ID as one of its secondary IDs). Handlers that
        report associations to alleles should report the representing feature in place of any such
        allele, using this lookup.
        Note - depends on prior construction of self.feature_lookup, including insertions.

        Args:
            session (Session): SQLAlchemy session for the query.

        """
        self.log.info('Build a lookup of features that represent alleles at the Alliance.')
        allele_type = aliased(Cvterm, name='allele_type')
        rel_type = aliased(Cvterm, name='rel_type')
        filters = (
            Feature.uniquename.op('~')(self.regex['allele']),
            allele_type.name.in_((self.feature_subtypes['allele'])),
            rel_type.name == 'is_represented_at_alliance_as',
        )
        results = session.query(FeatureRelationship.subject_id, FeatureRelationship.object_id).\
            select_from(FeatureRelationship).\
            join(rel_type, (rel_type.cvterm_id == FeatureRelationship.type_id)).\
            join(Feature, (Feature.feature_id == FeatureRelationship.subject_id)).\
            join(allele_type, (allele_type.cvterm_id == Feature.type_id)).\
            filter(*filters).\
            distinct()
        unknown_counter = 0
        obsolete_counter = 0
        many_counter = 0
        # An allele lacking an entry in this lookup is simply reported as itself, so any allele
        # skipped below keeps the current behavior; it is flagged as an error all the same.
        for allele_feature_id, replacement_feature_id in results:
            if allele_feature_id in self.allele_replacement_lookup.keys():
                self.log.error(f'The allele (feature_id={allele_feature_id}) has many features representing it at the Alliance, '
                               'but expected a one-to-one relationship; keeping only the first one found.')
                many_counter += 1
                continue
            if replacement_feature_id not in self.feature_lookup.keys():
                self.log.error(f'The allele (feature_id={allele_feature_id}) is represented at the Alliance by a feature '
                               f'(feature_id={replacement_feature_id}) missing from the feature_lookup; ignoring it.')
                unknown_counter += 1
                continue
            if self.feature_lookup[replacement_feature_id]['is_obsolete'] is True:
                obs_curie = self.feature_lookup[replacement_feature_id]['curie']
                self.log.error(f'The allele (feature_id={allele_feature_id}) is represented at the Alliance by an obsolete '
                               f'feature, {obs_curie}; ignoring it.')
                obsolete_counter += 1
                continue
            self.allele_replacement_lookup[allele_feature_id] = replacement_feature_id
        self.log.info(f'Found {len(self.allele_replacement_lookup)} alleles that are represented at the Alliance by another feature.')
        self.log.info(f'Ignored {unknown_counter} representing features not found in the feature_lookup.')
        self.log.info(f'Ignored {obsolete_counter} obsolete representing features.')
        self.log.info(f'Ignored {many_counter} extra representing features for alleles having many of them.')
        return

    # Add methods to be run by get_datatype_data() below.
    def get_entities(self, session, **kwargs):
        """Get primary FlyBase data entities.

        Args:
            session (Session): SQLAlchemy session for the query.

        Kwargs:
            reference (bool): If True, retrieves only non-obsolete objects from
                              a previous reference database; for incremental
                              updates.

        """
        reference_set = False
        if 'reference' in kwargs.keys() and kwargs['reference'] is True:
            reference_set = True
            self.incremental_update = True
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        if reference_set is True:
            self.log.info(f'Get {self.datatype} data entities from {chado_type} table (previous reference db for incremental update).')
        else:
            self.log.info(f'Get {self.datatype} data entities from {chado_type} table.')
        chado_table = self.chado_tables['main_table'][chado_type]
        filters = ()
        if self.ignore_list:
            if self.datatype == 'genotype':
                filters += (chado_table.genotype_id.not_in(self.ignore_list), )
            elif chado_type == 'grp':
                filters += (chado_table.grp_id.not_in(self.ignore_list), )
            else:
                filters += (chado_table.feature_id.not_in(self.ignore_list),)
        if self.datatype in self.regex.keys() and self.datatype != 'genotype':
            self.log.info(f'Use this regex: {self.regex[self.datatype]}')
            filters += (chado_table.uniquename.op('~')(self.regex[self.datatype]), )
        if self.datatype in self.feature_subtypes.keys():
            sub = self.feature_subtypes[self.datatype]
            self.log.info(f'Filter main table by these feature_subtypes: {sub}')
            filters += (Cvterm.name.in_((self.feature_subtypes[self.datatype])), )
        if self.testing:
            self.log.info(f'TESTING: limit to these entities: {self.test_set}')
            if self.datatype == 'genotype':
                filters += (chado_table.genotype_id.in_((self.test_set.keys())), )
            else:
                filters += (chado_table.uniquename.in_((self.test_set.keys())), )
        if filters == () and self.datatype != 'genotype':
            self.log.warning('Have no filters for the main FlyBase entity driver query.')
            raise

        if reference_set is True:
            # Get only current entitites from a reference db.
            # The cell_line table, oddly, has no "is_obsolete" column.
            if self.datatype != 'cell_line':
                filters += (chado_table.is_obsolete.is_(False), )
            # For genotypes, need to filter out old stock-only genotypes at this step.
            # The genotype.description is only used for FB genotypes in production.
            if self.datatype == 'genotype':
                filters += (chado_table.description.isnot(None), )
        if self.datatype in self.feature_subtypes.keys():
            results = session.query(chado_table).\
                select_from(chado_table).\
                join(Cvterm, (Cvterm.cvterm_id == chado_table.type_id)).\
                filter(*filters).\
                distinct()
        else:
            results = session.query(chado_table).\
                filter(*filters).\
                distinct()
        pkey_name = f'{chado_type}_id'
        self.log.info(f'Have this primary_key name: {pkey_name}')
        counter = 0
        for result in results:
            pkey_id = getattr(result, pkey_name)
            if reference_set is True:
                self.fb_reference_entity_ids.append(pkey_id)
            else:
                self.fb_data_entities[pkey_id] = self.fb_export_type(result)
            counter += 1
        if reference_set is True:
            self.log.info(f'Found {counter} FlyBase {self.datatype} entities in reference chado instance.')
        else:
            self.log.info(f'Found {counter} FlyBase {self.datatype} entities in chado.')
        return

    def get_entity_relationships(self, session, role, **kwargs):
        """Get relationships between primary FlyBase entities and other entities in the same chado table: e.g., feature_relationship, strain_relationship.

        This method is not applicable to relationships across datatypes, which should be queried by more tailored methods within more-datatype-specific
        handlers, as there are fewer similarities in data structure.

        Args:
            session (SQLAlchemy session): The session.
            role (str): Filter for relationships where the primary FB entities are the 'subject' or the 'object', no other values allowed.

        Keyword Args:
            rel_type (str or list): The CV term name for the relationship of interest. If none given, any rel_type allowed.
            entity_type (str or list): The CV term names for the types of related entities desired; if none given, any related entity type allowed.
            entity_regex (str): The regex for related entity uniquenames; if none given, any uniquename is allowed.

        """
        role_inverse = {
            'subject': 'object',
            'object': 'subject',
        }
        role_rel_type_buckets = {
            'subject': 'sbj_rel_ids_by_type',
            'object': 'obj_rel_ids_by_type',
        }
        role_feature_type_buckets = {
            'subject': 'sbj_rel_ids_by_obj_type',
            'object': 'obj_rel_ids_by_sbj_type',
        }
        if role not in role_inverse.keys():
            self.log.error(f'For "get_entity_relationships()", role was specified as "{role}"; only these values are allowed: "subject", "object".')
            raise
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        self.log.info(f'Get relationships from the {chado_type}_relationship table where the {self.datatype} is the {role}.')
        self.log.info(f'Use these additional criteria to filter relationships: {kwargs}')
        chado_table = self.chado_tables['main_table'][chado_type]
        entity_key_name = f'{chado_type}_id'
        chado_rel_table = self.chado_tables['relationships'][chado_type]
        primary_entity = aliased(chado_table, name='primary_entity')
        secondary_entity = aliased(chado_table, name='secondary_entity')
        primary_entity_type = aliased(Cvterm, name='primary_entity_type')
        secondary_entity_type = aliased(Cvterm, name='secondary_entity_type')
        rel_type = aliased(Cvterm, name='rel_type')
        if chado_rel_table is None:
            msg = 'The get_entity_relationships() method has been called unnecessarily, because for '
            msg += f'{self.datatype}s, there is no {self.datatype}_relationship table.'
            self.log.warning(msg)
            return
        chado_rel_pub_table = self.chado_tables['relationship_pubs'][chado_type]
        # Phase 1: Get all relationships.
        filters = (
            primary_entity.is_obsolete.is_(False),
            secondary_entity.is_obsolete.is_(False),
        )
        if self.datatype in self.regex.keys():
            self.log.info(f'Use this regex for primary entities: {self.regex[self.datatype]}')
            filters += (primary_entity.uniquename.op('~')(self.regex[self.datatype]), )
        if self.datatype in self.feature_subtypes.keys():
            self.log.debug(f'Filter main table for primary entities of these feature_subtypes: {self.feature_subtypes[self.datatype]}')
            filters += (primary_entity_type.name.in_((self.feature_subtypes[self.datatype])), )
        if self.testing:
            self.log.info(f'TESTING: limit to these entities: {self.test_set}')
            filters += (primary_entity.uniquename.in_((self.test_set.keys())), )
        if 'rel_type' in kwargs.keys():
            if type(kwargs['rel_type']) is not list:
                kwargs['rel_type'] = [kwargs['rel_type']]
            filters += (rel_type.name.in_((kwargs['rel_type'])), )
        if 'entity_type' in kwargs.keys():
            if type(kwargs['entity_type']) is str:
                if kwargs['entity_type'] in self.feature_subtypes.keys():
                    kwargs['entity_type'] = self.feature_subtypes[kwargs['entity_type']]
                else:
                    kwargs['entity_type'] = [kwargs['entity_type']]
            filters += (secondary_entity_type.name.in_((kwargs['entity_type'])), )
        if 'entity_regex' in kwargs.keys():
            filters += (secondary_entity.uniquename.op('~')(kwargs['entity_regex']), )
        if filters == ():
            self.log.warning('Have no filters for the main FlyBase entity driver query.')
            raise

        if self.datatype in self.feature_subtypes.keys():
            rel_results = session.query(chado_rel_table).\
                select_from(primary_entity).\
                join(primary_entity_type, (primary_entity_type.cvterm_id == primary_entity.type_id)).\
                join(chado_rel_table, (getattr(chado_rel_table, f'{role}_id') == getattr(primary_entity, entity_key_name))).\
                join(rel_type, (rel_type.cvterm_id == chado_rel_table.type_id)).\
                join(secondary_entity, (getattr(secondary_entity, entity_key_name) == getattr(chado_rel_table, f'{role_inverse[role]}_id'))).\
                join(secondary_entity_type, (secondary_entity_type.cvterm_id == secondary_entity.type_id)).\
                filter(*filters).\
                distinct()
        else:
            rel_results = session.query(chado_rel_table).\
                select_from(primary_entity).\
                join(chado_rel_table, (getattr(chado_rel_table, f'{role}_id') == getattr(primary_entity, entity_key_name))).\
                join(rel_type, (rel_type.cvterm_id == chado_rel_table.type_id)).\
                join(secondary_entity, (getattr(secondary_entity, entity_key_name) == getattr(chado_rel_table, f'{role_inverse[role]}_id'))).\
                filter(*filters).\
                distinct()
        rel_dict = {}    # A temporary feature_relationship_id-keyed dict of FBRelationship objects.
        rel_counter = 0
        for rel_result in rel_results:
            rel_id = getattr(rel_result, f'{chado_type}_relationship_id')
            rel_dict[rel_id] = fb_datatypes.FBRelationship(rel_result, f'{chado_type}_relationship')
            rel_counter += 1
        self.log.debug(f'Found {rel_counter} {chado_type}_relationships where the {self.datatype} is the {role}.')
        # Phase 2. Get pubs supporting relationships.
        if chado_rel_pub_table is None:
            rel_pub_results = []
        elif self.datatype in self.feature_subtypes.keys():
            rel_pub_results = session.query(chado_rel_pub_table).\
                select_from(primary_entity).\
                join(primary_entity_type, (primary_entity_type.cvterm_id == primary_entity.type_id)).\
                join(chado_rel_table, (getattr(chado_rel_table, f'{role}_id') == getattr(primary_entity, entity_key_name))).\
                join(rel_type, (rel_type.cvterm_id == chado_rel_table.type_id)).\
                join(secondary_entity, (getattr(secondary_entity, entity_key_name) == getattr(chado_rel_table, f'{role_inverse[role]}_id'))).\
                join(secondary_entity_type, (secondary_entity_type.cvterm_id == secondary_entity.type_id)).\
                join(chado_rel_pub_table).\
                filter(*filters).\
                distinct()
        else:
            rel_pub_results = session.query(chado_rel_pub_table).\
                select_from(primary_entity).\
                join(chado_rel_table, (getattr(chado_rel_table, f'{role}_id') == getattr(primary_entity, entity_key_name))).\
                join(rel_type, (rel_type.cvterm_id == chado_rel_table.type_id)).\
                join(secondary_entity, (getattr(secondary_entity, entity_key_name) == getattr(chado_rel_table, f'{role_inverse[role]}_id'))).\
                join(chado_rel_pub_table).\
                filter(*filters).\
                distinct()
        rel_pub_counter = 0
        for rel_pub_result in rel_pub_results:
            rel_id = getattr(rel_pub_result, f'{chado_type}_relationship_id')
            try:
                rel_dict[rel_id].pubs.append(rel_pub_result.pub_id)
                rel_pub_counter += 1
            except KeyError:
                pass
        self.log.debug(f'Found {rel_pub_counter} {chado_type}_relationship_pubs where the {self.datatype} is the {role}.')
        # Phase 3. Get rel props/prop_pubs (for feature only).
        if chado_type == 'feature':
            # First get feature_relationshipprops.
            filters += (rel_type.name.not_in((['orthologous_to', 'paralogous_to'])), )
            rel_prop_results = session.query(FeatureRelationshipprop).\
                select_from(primary_entity).\
                join(primary_entity_type, (primary_entity_type.cvterm_id == primary_entity.type_id)).\
                join(chado_rel_table, (getattr(chado_rel_table, f'{role}_id') == getattr(primary_entity, entity_key_name))).\
                join(rel_type, (rel_type.cvterm_id == chado_rel_table.type_id)).\
                join(secondary_entity, (getattr(secondary_entity, entity_key_name) == getattr(chado_rel_table, f'{role_inverse[role]}_id'))).\
                join(secondary_entity_type, (secondary_entity_type.cvterm_id == secondary_entity.type_id)).\
                join(FeatureRelationshipprop, (FeatureRelationshipprop.feature_relationship_id == chado_rel_table.feature_relationship_id)).\
                filter(*filters).\
                distinct()
            rel_prop_dict = {}    # A temporary feature_relationshipprop_id-keyed dict of FBProp objects.
            rel_prop_counter = 0
            for rel_prop_result in rel_prop_results:
                rel_prop_dict[rel_prop_result.feature_relationshipprop_id] = fb_datatypes.FBProp(rel_prop_result)
                rel_prop_counter += 1
            self.log.debug(f'Found {rel_prop_counter} relevant feature_relationshipprops.')
            # Second, get pubs for these feature_relationshipprops.
            rel_prop_pub_results = session.query(FeatureRelationshippropPub).distinct()
            rel_prop_pub_counter = 0
            for rel_prop_pub_result in rel_prop_pub_results:
                feat_relprop_id = rel_prop_pub_result.feature_relationshipprop_id
                if feat_relprop_id in rel_prop_dict.keys():
                    rel_prop_dict[feat_relprop_id].pubs.append(rel_prop_pub_result.pub_id)
                    rel_prop_pub_counter += 1
            self.log.debug(f'Found {rel_prop_pub_counter} relevant feature_relationshipprop pubs.')
            # Third, integrate relationshipprops with relationships.
            props_for_rel_counter = 0
            rel_with_prop_counter = 0
            for rel_prop in rel_prop_dict.values():
                feat_rel_id = rel_prop.chado_obj.feature_relationship_id
                rel_prop_type_name = rel_prop.chado_obj.type.name
                if feat_rel_id in rel_dict.keys():
                    props_for_rel_counter += 1
                    try:
                        rel_dict[feat_rel_id].props_by_type[rel_prop_type_name].append(rel_prop)
                    except KeyError:
                        rel_dict[feat_rel_id].props_by_type[rel_prop_type_name] = [rel_prop]
                        rel_with_prop_counter += 1
            self.log.debug(f'Found {props_for_rel_counter} relevant props for {rel_with_prop_counter} relevant feature_relationships.')
        # Phase 4. Add rel info to entities.
        assignment_counter = 0
        rel_type_tally = {}
        # Assign the rel to the appropriate entity.
        for rel_id, rel in rel_dict.items():
            # First associate the relationship with the entity.
            entity_id = getattr(rel.chado_obj, f'{role}_id')
            if entity_id not in self.fb_data_entities:
                continue
            self.fb_data_entities[entity_id].rels_by_id[rel_id] = rel
            # Then sort the relationship into the appropriate relationship type bucket.
            rel_type = rel.chado_obj.type.name
            entity_rel_dict = getattr(self.fb_data_entities[entity_id], role_rel_type_buckets[role])
            try:
                entity_rel_dict[rel_type].append(rel_id)
                assignment_counter += 1
            except KeyError:
                entity_rel_dict[rel_type] = [rel_id]
                assignment_counter += 1
            # Tally
            try:
                rel_type_tally[rel_type] += 1
            except KeyError:
                rel_type_tally[rel_type] = 1
        self.log.info(f'Indexed {assignment_counter} {chado_type}_relationships by relationship type where the {self.datatype} is the {role}.')
        self.log.debug(f'Found these types of {chado_type}_relationship types where the {self.datatype} is the {role}:')
        ordered_rel_types = sorted(list(rel_type_tally.keys()))
        for rel_type in ordered_rel_types:
            self.log.debug(f'table={chado_type}_relationship, role={role}, rel_type={rel_type}, count={rel_type_tally[rel_type]}.')
        if chado_type != 'feature':
            return
        # For features only, also sort relationships by type of related entity.
        feature_type_tally = {}
        new_assignment_counter = 0
        feat_type_skipped = 0
        for rel_id, rel in rel_dict.items():
            entity_id = getattr(rel.chado_obj, f'{role}_id')
            if entity_id not in self.fb_data_entities:
                continue
            entity_rel_dict = getattr(self.fb_data_entities[entity_id], role_feature_type_buckets[role])
            rel_feat_id = getattr(rel.chado_obj, f'{role_inverse[role]}_id')
            try:
                rel_feat_type = self.feature_lookup[rel_feat_id]['type']
            except KeyError:
                feat_type_skipped += 1
                continue
            try:
                entity_rel_dict[rel_feat_type].append(rel_id)
                new_assignment_counter += 1
            except KeyError:
                entity_rel_dict[rel_feat_type] = [rel_id]
                new_assignment_counter += 1
            # Tally
            try:
                feature_type_tally[rel_feat_type] += 1
            except KeyError:
                feature_type_tally[rel_feat_type] = 1
        self.log.debug(f'Indexed {new_assignment_counter} {chado_type}_relationships by {role_inverse[role]} type where the {self.datatype} is the {role}.')
        self.log.debug(f'Skipped {feat_type_skipped} feature_relationships to non-FB-curie features.')
        self.log.debug(f'Found these types of features in {chado_type}_relationship, with a/an {self.datatype} as the {role}:')
        ordered_feat_types = sorted(list(feature_type_tally.keys()))
        for feat_type in ordered_feat_types:
            self.log.debug(f'table={chado_type}_relationship, feat_type={feat_type}, count={feature_type_tally[feat_type]}.')
        return

    def get_entity_cvterms(self, session):
        """Get CV term annotations for FlyBase entities."""
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        self.log.info(f'Get CV term annotations from the {chado_type}_cvterm table for {self.datatype} entities.')
        chado_table = self.chado_tables['main_table'][chado_type]
        entity_key_name = f'{chado_type}_id'
        cvterm_table = self.chado_tables['cvterms'][chado_type]
        cvtermprop_table = self.chado_tables['cvtermprops'][chado_type]
        entity_type = aliased(Cvterm, name='entity_type')
        annotated_cvterm = aliased(Cvterm, name='annotated_cvterm')
        # Phase 1: Get all CV term annotations, except for allele-DO and gene-GO (handled elsewhere).
        excluded_cv_names = []
        if self.datatype == 'allele':
            excluded_cv_names.append('disease_ontology')
        elif self.datatype == 'gene':
            excluded_cv_names.extend(['cellular_component', 'biological_process', 'molecular_function'])
        filters = (
            Cv.name.not_in((excluded_cv_names)),
        )
        if self.datatype in self.regex.keys() and self.datatype != 'genotype':
            self.log.debug(f'Use this regex for primary entities: {self.regex[self.datatype]}')
            filters += (chado_table.uniquename.op('~')(self.regex[self.datatype]), )
        if self.datatype in self.feature_subtypes.keys():
            self.log.debug(f'Filter main table for entities of these feature_subtypes: {self.feature_subtypes[self.datatype]}')
            filters += (entity_type.name.in_((self.feature_subtypes[self.datatype])), )
        if self.testing:
            self.log.debug(f'TESTING: limit to these entities: {self.test_set}')
            if self.datatype == 'genotype':
                filters += (chado_table.genotype_id.in_((self.test_set.keys())), )
            else:
                filters += (chado_table.uniquename.in_((self.test_set.keys())), )
        if filters == () and self.datatype != 'genotype':
            self.log.warning('Have no filters for the main FlyBase entity driver query.')
            raise
        if self.datatype in self.feature_subtypes.keys():
            cvterm_results = session.query(cvterm_table).\
                select_from(chado_table).\
                join(entity_type, (entity_type.cvterm_id == chado_table.type_id)).\
                join(cvterm_table, (getattr(cvterm_table, entity_key_name) == getattr(chado_table, entity_key_name))).\
                join(annotated_cvterm, (annotated_cvterm.cvterm_id == cvterm_table.cvterm_id)).\
                join(Cv, (Cv.cv_id == annotated_cvterm.cv_id)).\
                filter(*filters).\
                distinct()
        else:
            cvterm_results = session.query(cvterm_table).\
                select_from(chado_table).\
                join(cvterm_table, (getattr(cvterm_table, entity_key_name) == getattr(chado_table, entity_key_name))).\
                join(annotated_cvterm, (annotated_cvterm.cvterm_id == cvterm_table.cvterm_id)).\
                join(Cv, (Cv.cv_id == annotated_cvterm.cv_id)).\
                filter(*filters).\
                distinct()
        cvterm_annotation_dict = {}    # A temporary entity_cvterm_id-keyed dict of FBCVTermAnnotation objects.
        counter = 0
        for cvterm_result in cvterm_results:
            cvt_anno_id = getattr(cvterm_result, f'{chado_type}_cvterm_id')
            cvterm_annotation_dict[cvt_anno_id] = fb_datatypes.FBCVTermAnnotation(cvterm_result, f'{chado_type}_cvterm')
            counter += 1
        self.log.info(f'Found {counter} {chado_type}_cvterm annotations.')
        # Phase 2. Get props for these CV term annotations.
        if cvtermprop_table is None:
            cvtermprop_results = []
        elif self.datatype in self.feature_subtypes.keys():
            cvtermprop_results = session.query(cvtermprop_table).\
                select_from(chado_table).\
                join(entity_type, (entity_type.cvterm_id == chado_table.type_id)).\
                join(cvterm_table, (getattr(cvterm_table, entity_key_name) == getattr(chado_table, entity_key_name))).\
                join(annotated_cvterm, (annotated_cvterm.cvterm_id == cvterm_table.cvterm_id)).\
                join(Cv, (Cv.cv_id == annotated_cvterm.cv_id)).\
                join(cvtermprop_table, (getattr(cvtermprop_table, f'{chado_type}_cvterm_id') == getattr(cvterm_table, f'{chado_type}_cvterm_id'))).\
                filter(*filters).\
                distinct()
        else:
            cvtermprop_results = session.query(cvtermprop_table).\
                select_from(chado_table).\
                join(cvterm_table, (getattr(cvterm_table, entity_key_name) == getattr(chado_table, entity_key_name))).\
                join(annotated_cvterm, (annotated_cvterm.cvterm_id == cvterm_table.cvterm_id)).\
                join(Cv, (Cv.cv_id == annotated_cvterm.cv_id)).\
                join(cvtermprop_table, (getattr(cvtermprop_table, f'{chado_type}_cvterm_id') == getattr(cvterm_table, f'{chado_type}_cvterm_id'))).\
                filter(*filters).\
                distinct()
        cvterm_prop_counter = 0
        skipped_counter = 0
        cvterm_rel_name = f'{chado_type}_cvterm'
        for cvtermprop_result in cvtermprop_results:
            entity_cvterm_id = getattr(cvtermprop_result, f'{chado_type}_cvterm_id')
            entity_prop_type_name = self.cvterm_lookup[cvtermprop_result.type_id]['name']
            cvterm_obj = getattr(cvtermprop_result, cvterm_rel_name)
            entity_obj = getattr(cvterm_obj, chado_type)
            entity_id = getattr(entity_obj, f'{chado_type}_id')
            if entity_id in self.ignore_list:
                continue
            elif entity_id not in self.fb_data_entities:
                # FTA-264: expected whenever the export set is a subset of the features the chado
                # query matches - the cassette datatype shares the FBal regex with alleles, so
                # every annotation on a non-cassette allele lands here. Counted and reported once
                # below; the per-entity lines are DEBUG because a normal run produces ~180,000.
                if not self.testing:  # test sets have some none fb_data BIUT real data should not
                    skipped_counter += 1
                    if skipped_counter < 10:
                        self.log.debug(f"Entity_id:{entity_id} not in the {self.datatype} export set "
                                       f"({chado_type} {entity_obj}); ignore_list holds {len(self.ignore_list)} ids.")
                continue

            if entity_prop_type_name in self.fb_data_entities[entity_id].prop_data:  # only store those we are interested in
                prop_data = {'name': cvterm_obj.cvterm.name,
                             'type': cvterm_obj.cvterm.cv.name,
                             'pub': cvterm_obj.pub.uniquename,
                             'accession': cvterm_obj.cvterm.dbxref.accession}
                self.fb_data_entities[entity_id].prop_data[entity_prop_type_name].append(prop_data)
            if entity_prop_type_name in cvterm_annotation_dict[entity_cvterm_id].props_by_type.keys():
                cvterm_annotation_dict[entity_cvterm_id].props_by_type[entity_prop_type_name].append(fb_datatypes.FBProp(cvtermprop_result))
                cvterm_prop_counter += 1
            else:
                cvterm_annotation_dict[entity_cvterm_id].props_by_type[entity_prop_type_name] = [fb_datatypes.FBProp(cvtermprop_result)]
                cvterm_prop_counter += 1
        if skipped_counter:
            self.log.info(f'Skipped {skipped_counter} {chado_type}_cvtermprops on features outside the '
                          f'{self.datatype} export set (expected when the set is a subset of the query).')
        self.log.info(f'Found {cvterm_prop_counter} {chado_type}_cvtermprops for {self.datatype}s.')
        # Phase 3. Add rel info to entities.
        assignment_counter = 0
        skipped_counter = 0
        # Assign the CVTermAnnotation to the appropriate entity.
        for cvt_anno_id, cvt_anno in cvterm_annotation_dict.items():
            # First, associate the relationship with the entity.
            entity_id = getattr(cvt_anno.chado_obj, f'{chado_type}_id')
            if entity_id in self.ignore_list:
                continue
            if entity_id not in self.fb_data_entities:  # (ie constructs/cassettes)
                # FTA-264: same expected skip as above; DEBUG per entity, counted for one summary.
                if not self.testing:  # test sets have some none fb_data
                    skipped_counter += 1
                    if skipped_counter < 10:
                        self.log.debug(f"Entity_id:{entity_id} not in the {self.datatype} export set.")
                continue
            self.fb_data_entities[entity_id].cvt_annos_by_id[cvt_anno_id] = cvt_anno
            # Second, sort the CVTermAnnotations by CV name.
            cv_name = cvt_anno.chado_obj.cvterm.cv.name
            if cv_name in self.fb_data_entities[entity_id].cvt_anno_ids_by_cv.keys():
                self.fb_data_entities[entity_id].cvt_anno_ids_by_cv[cv_name].append(cvt_anno_id)
            else:
                self.fb_data_entities[entity_id].cvt_anno_ids_by_cv[cv_name] = [cvt_anno_id]
            # Third, sort the CVTermAnnotations by CV term name.
            cvt_anno_name = cvt_anno.chado_obj.cvterm.name
            if cvt_anno_name in self.fb_data_entities[entity_id].cvt_anno_ids_by_term.keys():
                self.fb_data_entities[entity_id].cvt_anno_ids_by_term[cvt_anno_name].append(cvt_anno_id)
            else:
                self.fb_data_entities[entity_id].cvt_anno_ids_by_term[cvt_anno_name] = [cvt_anno_id]
            # Fourth, sort the CVTermAnnotations by prop type.
            for prop_type_name in cvt_anno.props_by_type.keys():
                if prop_type_name in self.fb_data_entities[entity_id].cvt_anno_ids_by_prop.keys():
                    self.fb_data_entities[entity_id].cvt_anno_ids_by_prop[prop_type_name].append(cvt_anno_id)
                else:
                    self.fb_data_entities[entity_id].cvt_anno_ids_by_prop[prop_type_name] = [cvt_anno_id]
            assignment_counter += 1
        if skipped_counter:
            self.log.info(f'Skipped {skipped_counter} {chado_type}_cvterm annotations on features outside '
                          f'the {self.datatype} export set (expected when the set is a subset of the query).')
        self.log.debug(f'Indexed {assignment_counter} {chado_type}_cvterm annotations.')
        return

    def get_entityprops(self, session):
        """Get primary FlyBase data entity props."""
        self.log.info('Get primary FlyBase data entity props.')
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        self.log.info(f'Get {self.datatype} props from {chado_type}prop table.')
        chado_table = self.chado_tables['main_table'][chado_type]
        subject_key_name = f'{chado_type}_id'
        chado_prop_table = self.chado_tables['props'][chado_type]
        chado_prop_pub_table = self.chado_tables['prop_pubs'][chado_type]
        # Phase 1: Get all props.
        # Use aliased Cvterm to avoid join ambiguity when the prop table
        # also has a type_id foreign key to cvterm (e.g., Grpprop).
        entity_type = aliased(Cvterm, name='entity_type')
        filters = ()
        if self.datatype in self.regex.keys():
            self.log.info(f'Use this regex: {self.regex[self.datatype]}')
            filters += (chado_table.uniquename.op('~')(self.regex[self.datatype]), )
        if self.datatype in self.feature_subtypes.keys():
            self.log.info(f'Filter main table by these feature_subtypes: {self.feature_subtypes[self.datatype]}')
            filters += (entity_type.name.in_((self.feature_subtypes[self.datatype])), )
        if self.testing:
            self.log.info(f'TESTING: limit to these entities: {self.test_set}')
            if self.datatype == 'genotype':
                filters += (chado_table.genotype_id.in_((self.test_set.keys())), )
            else:
                filters += (chado_table.uniquename.in_((self.test_set.keys())), )
                # Only get for those we are interested in i.e. in self.fb_data_entities
                fkey_col = getattr(chado_table, subject_key_name)
                filters += (fkey_col.in_((self.fb_data_entities.keys())), )
        if filters == () and self.datatype != 'genotype':
            self.log.warning('Have no filters for the main FlyBase entity driver query.')
            raise

        if self.datatype in self.feature_subtypes.keys():
            prop_results = session.query(chado_prop_table).\
                select_from(chado_table).\
                join(chado_prop_table).\
                join(entity_type, (entity_type.cvterm_id == chado_table.type_id)).\
                filter(*filters).\
                distinct()
        else:
            prop_results = session.query(chado_prop_table).\
                select_from(chado_table).\
                join(chado_prop_table).\
                filter(*filters).\
                distinct()
        prop_dict = {}    # A temporary prop_id-keyed dict of prop objects.
        prop_counter = 0
        for prop_result in prop_results:
            prop_id = getattr(prop_result, f'{chado_type}prop_id')
            prop_dict[prop_id] = fb_datatypes.FBProp(prop_result)
            prop_counter += 1
        self.log.info(f'Found {prop_counter} {chado_type}props for {self.datatype}s.')
        # Phase 2. Get pubs supporting props.
        if self.datatype in self.feature_subtypes.keys():
            prop_pub_results = session.query(chado_prop_pub_table).\
                select_from(chado_table).\
                join(chado_prop_table).\
                join(entity_type, (entity_type.cvterm_id == chado_table.type_id)).\
                join(chado_prop_pub_table).\
                filter(*filters).\
                distinct()
        else:
            prop_pub_results = session.query(chado_prop_pub_table).\
                select_from(chado_table).\
                join(chado_prop_table).\
                join(chado_prop_pub_table).\
                filter(*filters).\
                distinct()
        prop_pub_counter = 0
        for prop_pub_result in prop_pub_results:
            prop_id = getattr(prop_pub_result, f'{chado_type}prop_id')
            try:
                prop_dict[prop_id].pubs.append(prop_pub_result.pub_id)
                prop_pub_counter += 1
            except KeyError:
                pass
        self.log.info(f'Found {prop_pub_counter} {chado_type}prop_pubs for {self.datatype}s.')
        # Phase 3. Add prop info to entities.
        assignment_counter = 0
        prop_type_tally = {}
        for prop in prop_dict.values():
            # Assign the prop to the appropriate entity.
            subject_id = getattr(prop.chado_obj, subject_key_name)
            if subject_id not in self.fb_data_entities:
                continue
            try:
                self.fb_data_entities[subject_id].props_by_type[prop.chado_obj.type.name].append(prop)
                assignment_counter += 1
            except KeyError:
                self.fb_data_entities[subject_id].props_by_type[prop.chado_obj.type.name] = [prop]
                assignment_counter += 1
            # Tally
            try:
                prop_type_tally[prop.chado_obj.type.name] += 1
            except KeyError:
                prop_type_tally[prop.chado_obj.type.name] = 1
        self.log.info(f'Assigned {assignment_counter} {chado_type}props to {self.datatype}s.')
        self.log.info(f'Found these types of {chado_type}props:')
        ordered_prop_types = sorted(list(prop_type_tally.keys()))
        for prop_type in ordered_prop_types:
            self.log.debug(f'table={chado_type}, prop_type={prop_type}, count={prop_type_tally[prop_type]}.')
        return

    def get_entity_pubs(self, session):
        """Get pubs directly associated with FlyBase data entities."""
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        asso_chado_table = self.chado_tables['pubs'][chado_type]
        self.log.info(f'Get pubs for {self.datatype} data entities from {asso_chado_table}.')
        main_pkey_name = f'{chado_type}_id'
        fkey_col = self.get_foreign_key_column(asso_chado_table, main_pkey_name)
        filters = (
            fkey_col.in_((self.fb_data_entities.keys())),
        )
        results = session.query(asso_chado_table).\
            filter(*filters).\
            distinct()
        counter = 0
        pass_counter = 0
        for result in results:
            entity_pkey_id = getattr(result, main_pkey_name)
            try:
                self.fb_data_entities[entity_pkey_id].pub_associations.append(result)
                counter += 1
            except KeyError:
                pass_counter += 1
        self.log.info(f'Found {counter} pubs for {self.datatype} entities.')
        self.log.info(f'Ignored {pass_counter} pubs for irrelevant {self.datatype} entities.')
        return

    def get_entity_synonyms(self, session):
        """Get synonyms for the FlyBase data entities."""
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        asso_chado_table = self.chado_tables['synonyms'][chado_type]
        self.log.info(f'Get synonyms for {self.datatype} data entities from {asso_chado_table}.')
        main_pkey_name = f'{chado_type}_id'
        fkey_col = self.get_foreign_key_column(asso_chado_table, main_pkey_name)
        filters = (
            fkey_col.in_((self.fb_data_entities.keys())),
        )
        results = session.query(asso_chado_table).\
            filter(*filters).\
            distinct()
        counter = 0
        pass_counter = 0
        for result in results:
            entity_pkey_id = getattr(result, main_pkey_name)
            try:
                self.fb_data_entities[entity_pkey_id].synonyms.append(result)
                counter += 1
            except KeyError:
                pass_counter += 1
        self.log.info(f'Found {counter} synonyms for {self.datatype} entities.')
        self.log.info(f'Ignored {pass_counter} synonyms for irrelevant {self.datatype} entities.')
        return

    def get_entity_fb_xrefs(self, session):
        """Get secondary FB xrefs for the FlyBase data entities."""
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        asso_chado_table = self.chado_tables['dbxrefs'][chado_type]
        self.log.info(f'Get non-current FlyBase xrefs for {self.datatype} data entities from {asso_chado_table}.')
        main_pkey_name = f'{chado_type}_id'
        fkey_col = self.get_foreign_key_column(asso_chado_table, main_pkey_name)
        filters = (
            fkey_col.in_((self.fb_data_entities.keys())),
            asso_chado_table.is_current.is_(False),
            Db.name == 'FlyBase',
        )
        results = session.query(asso_chado_table).\
            join(Dbxref, (Dbxref.dbxref_id == asso_chado_table.dbxref_id)).\
            join(Db, (Db.db_id == Dbxref.db_id)).\
            filter(*filters).\
            distinct()
        counter = 0
        pass_counter = 0
        for result in results:
            entity_pkey_id = getattr(result, main_pkey_name)
            try:
                self.fb_data_entities[entity_pkey_id].fb_sec_dbxrefs.append(result)
                counter += 1
            except KeyError:
                pass_counter += 1
        self.log.info(f'Found {counter} FB xrefs for {self.datatype} entities.')
        self.log.info(f'Ignored {pass_counter} FB xrefs for irrelevant {self.datatype} entities.')
        return

    def get_entity_xrefs(self, session):
        """Get all other xrefs for the FlyBase data entities."""
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        asso_chado_table = self.chado_tables['dbxrefs'][chado_type]
        self.log.info(f'Get non-FlyBase xrefs for {self.datatype} data entities from {asso_chado_table}.')
        main_pkey_name = f'{chado_type}_id'
        fkey_col = self.get_foreign_key_column(asso_chado_table, main_pkey_name)
        filters = (
            fkey_col.in_((self.fb_data_entities.keys())),
            asso_chado_table.is_current.is_(True),
            Db.name != 'FlyBase',
            # Db.name.in_((self.fb_agr_db_dict.keys()))
        )
        results = session.query(asso_chado_table).\
            join(Dbxref, (Dbxref.dbxref_id == asso_chado_table.dbxref_id)).\
            join(Db, (Db.db_id == Dbxref.db_id)).\
            filter(*filters).\
            distinct()
        counter = 0
        pass_counter = 0
        for result in results:
            entity_pkey_id = getattr(result, main_pkey_name)
            try:
                self.fb_data_entities[entity_pkey_id].dbxrefs.append(result)
                counter += 1
            except KeyError:
                pass_counter += 1
        self.log.info(f'Found {counter} xrefs for {self.datatype} entities.')
        self.log.info(f'Ignored {pass_counter} xrefs for irrelevant {self.datatype} entities.')
        return

    def get_entity_timestamps(self, session):
        """Get timestamps for data entities."""
        self.log.info(f'Get timestamps for FlyBase {self.datatype} entities.')
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype
        entity_table_counter = 0
        audit_chado_counter = 0
        # Get distinct timestamps for each entity (do not distinguish by action, etc).
        for i in self.fb_data_entities.values():
            if i.timeaccessioned is not None:
                i.new_timestamps.append(i.timeaccessioned)
                i.timestamps.append(i.timeaccessioned)
                entity_table_counter += 1
            else:
                audit_query = f"""
                SELECT DISTINCT record_pkey, transaction_timestamp
                FROM audit_chado
                WHERE audited_table = '{chado_type}'
                  AND audit_transaction = 'I'
                  AND record_pkey = {i.db_primary_id};
                """
                TIMESTAMP = 1
                audit_results = session.execute(audit_query).fetchall()
                for row in audit_results:
                    i.new_timestamps.append(row[TIMESTAMP])
                    i.timestamps.append(row[TIMESTAMP])
                    audit_chado_counter += 1
            if i.timelastmodified is not None:
                i.timestamps.append(i.timelastmodified)
                entity_table_counter += 1
            else:
                audit_query = f"""
                SELECT DISTINCT record_pkey, transaction_timestamp
                FROM audit_chado
                WHERE audited_table = '{chado_type}'
                  AND record_pkey = {i.db_primary_id};
                """
                TIMESTAMP = 1
                audit_results = session.execute(audit_query).fetchall()
                for row in audit_results:
                    i.timestamps.append(row[TIMESTAMP])
                audit_chado_counter += 1
        self.log.info(f'Obtained {entity_table_counter} timestamps directly from the {chado_type} table.')
        self.log.info(f'Obtained {audit_chado_counter} timestamps directly from the audit_chado table.')

    # Add methods to be run by synthesize_info() below.
    def flag_new_additions_and_obsoletes(self):
        """Flag entities that are new additions or new obsoletes, if applicable."""
        if self.incremental_update is False:
            return
        self.log.info('Flag new additions and new obsoletes in chado relative to the reference db.')
        new_addition_counter = 0
        new_obsolete_counter = 0
        for fb_data_entity in self.fb_data_entities.values():
            if self.datatype == 'cell_line':
                if fb_data_entity.db_primary_id not in self.fb_reference_entity_ids:
                    fb_data_entity.is_new_addition = True
                    new_addition_counter += 1
            else:
                if (fb_data_entity.chado_obj.is_obsolete is False and fb_data_entity.db_primary_id not in self.fb_reference_entity_ids):
                    fb_data_entity.is_new_addition = True
                    new_addition_counter += 1
                elif (fb_data_entity.chado_obj.is_obsolete is True and fb_data_entity.db_primary_id in self.fb_reference_entity_ids):
                    fb_data_entity.is_new_obsolete = True
                    new_obsolete_counter += 1
        self.log.info(f'Found {new_addition_counter} new {self.datatype} entities in chado relative to the reference db.')
        self.log.info(f'Found {new_obsolete_counter} newly obsoleted {self.datatype} entities in chado relative to the reference db.')
        return

    def synthesize_ncbi_taxon_id(self):
        """Determine the NCBITaxon ID for FB entities."""
        self.log.info('Determine the NCBITaxon ID for FB entities.')
        for fb_data_entity in self.fb_data_entities.values():
            # Catch cases where the FB data entity has no organism_id: e.g., genotype.
            # These datatypes will have special handling in the datatype-specific handlers.
            try:
                organism_id = fb_data_entity.organism_id
            except AttributeError:
                self.log.warning(f'No organism_id for {fb_data_entity}.')
                return
            # Catch cases where the FB data entity has no corresponding NCBITaxon ID.
            fb_data_entity.ncbi_taxon_id = self.organism_lookup[organism_id]['taxon_curie']
            if fb_data_entity.ncbi_taxon_id == 'NCBITaxon:32644':
                self.log.warning(f'{fb_data_entity} has "unidentified" NCBITaxon ID.')
        return

    def synthesize_secondary_ids(self):
        """Process secondary IDs and into a list of old FB uniquename curies."""
        self.log.info('Process secondary IDs and return a list of old FB uniquenames.')
        for fb_data_entity in self.fb_data_entities.values():
            secondary_ids = []
            for xref in fb_data_entity.fb_sec_dbxrefs:
                secondary_ids.append(f'FB:{xref.dbxref.accession}')
            # FTA-232: sorted, not list(set(...)) - these are strings, and Python randomises string
            # hashing per process, so an unsorted set made two exports of identical chado data differ
            # in the exported secondary_identifiers order.
            fb_data_entity.alt_fb_ids = sorted(set(fb_data_entity.alt_fb_ids).union(set(secondary_ids)))
        return

    def synthesize_synonyms(self):
        """Synthesize synonyms from Synonym association objects."""
        self.log.info('#### Synthesize synonyms.')
        # Dict for converting FB synonym types to AGR synonym types.
        # Types in EXCLUDED_SYNONYM_TYPES ("nickname") are skipped below and need no entry here.
        synonym_type_conversion = {
            'symbol': 'nomenclature_symbol',
            'fullname': 'full_name',
            'synonym': 'unspecified',
        }
        # AGR name types that represent a symbol, as opposed to a full name or a plain synonym.
        symbol_type_names = ['nomenclature_symbol', 'systematic_name']
        # FTA-238: only genes may carry a systematic name. Steven, Gillian and Gil all confirmed
        # (FTA-238, 2026-08-11) that "systematic" is a gene concept and that the Alliance slot is
        # gene_systematic_name, scoped to genes, so no other data class may retype a symbol this way.
        # Previously every caller of this method did, which mistyped 46,315 of 47,953 exported
        # systematic_name DTOs - almost all of them allele symbols of unnamed genes. Applying FBti
        # lineIDs or FBsn stock IDs as systematic names would need a chado flag, not a string pattern,
        # and is deliberately out of scope here.
        retype_systematic_names = self.datatype == 'gene'
        excluded_counter = 0
        for fb_data_entity in self.fb_data_entities.values():
            # For each entity, gather synonym_id-keyed dict of synonym info.
            for feat_syno in fb_data_entity.synonyms:
                # FTA-244: never export nicknames (see EXCLUDED_SYNONYM_TYPES).
                if feat_syno.synonym.type.name in EXCLUDED_SYNONYM_TYPES:
                    excluded_counter += 1
                    continue
                try:
                    fb_data_entity.synonym_dict[feat_syno.synonym_id]['is_current'].append(feat_syno.is_current)
                    fb_data_entity.synonym_dict[feat_syno.synonym_id]['is_internal'].append(feat_syno.is_internal)
                    fb_data_entity.synonym_dict[feat_syno.synonym_id]['pub_ids'].append(feat_syno.pub_id)
                except KeyError:
                    syno_dict = {
                        'name_type_name': synonym_type_conversion[feat_syno.synonym.type.name],
                        'format_text': feat_syno.synonym.name,
                        'display_text': sub_sup_sgml_to_html(feat_syno.synonym.synonym_sgml),
                        'is_current': [feat_syno.is_current],
                        'is_internal': [feat_syno.is_internal],
                        'pub_ids': [feat_syno.pub_id],
                        'pub_curies': []
                    }
                    fb_data_entity.synonym_dict[feat_syno.synonym_id] = syno_dict
            # Go back over each synonym and refine each
            for syno_id, syno_dict in fb_data_entity.synonym_dict.items():
                # Then modify attributes as needed.
                # Identify systematic names (genes only - see retype_systematic_names above).
                is_nomenclature_symbol = syno_dict['name_type_name'] == 'nomenclature_symbol'
                if retype_systematic_names and is_nomenclature_symbol and re.match(self.regex['systematic_name'], syno_dict['format_text']):
                    syno_dict['name_type_name'] = 'systematic_name'
                # Classify is_current (convert list of booleans into a single boolean).
                if True in syno_dict['is_current']:
                    syno_dict['is_current'] = True
                else:
                    syno_dict['is_current'] = False
                # Demote symbols inherited from a superseded entity: an FBal absorbed by its FBti brings its own
                # current symbol along, which is not a current name of the insertion that absorbed it. The
                # entity's own name is exempt in case the two entities share a symbol. Only symbols are demoted:
                # ~195 insertions take their current full name from a merged allele, and per Gillian (FTA-234,
                # 2026-08-11) they should keep it, since FBti have no full names of their own to overwrite.
                is_merged_symbol = syno_id in fb_data_entity.merged_synonym_ids and syno_dict['name_type_name'] in symbol_type_names
                if syno_dict['is_current'] is True and is_merged_symbol and syno_dict['format_text'] != fb_data_entity.name:
                    syno_dict['is_current'] = False
                # FTA-236: a balancer's names must never rival the parent aberration's own. Unlike
                # merged_synonym_ids this covers full names too: map_synonyms() sets no
                # allele_full_name_dto at all when it finds two current full names, so an undemoted
                # balancer full name would delete the aberration's own from the export. The entity's
                # own name is exempt for the same reason as above - a synonym_id can be shared by both
                # features, and the entity must never lose its own name.
                is_demoted = syno_id in fb_data_entity.demoted_synonym_ids
                if syno_dict['is_current'] is True and is_demoted and syno_dict['format_text'] != fb_data_entity.name:
                    syno_dict['is_current'] = False
                # Classify is_internal (convert list of booleans into a single boolean).
                if False in syno_dict['is_internal']:
                    syno_dict['is_internal'] = False
                else:
                    syno_dict['is_internal'] = True
                # Convert pub_ids into pub_curies.
                syno_dict['pub_curies'] = self.lookup_pub_curies(syno_dict['pub_ids'])
                # Pick out current symbol for the entity.
                if syno_dict['is_current'] is True and syno_dict['name_type_name'] in ['systematic_name', 'nomenclature_symbol']:
                    # Add extra check for FBti alleles that inherit current symbols of FBal alleles.
                    if syno_dict['format_text'] == fb_data_entity.name:
                        fb_data_entity.curr_fb_symbol = syno_dict['display_text']
                # Pick out current full name for the entity.
                if syno_dict['is_current'] is True and syno_dict['name_type_name'] == 'full_name':
                    fb_data_entity.curr_fb_fullname = syno_dict['display_text']
        self.log.info(f'Skipped {excluded_counter} synonym associations of excluded chado types {EXCLUDED_SYNONYM_TYPES}.')
        return

    def synthesize_pubs(self):
        """Collect pub_ids associated directly or indirectly with the entity."""
        self.log.info('Collect pub_ids associated directly or indirectly with the entity.')
        pub_sources = ['pub_associations', 'synonyms']
        for fb_data_entity in self.fb_data_entities.values():
            for pub_source in pub_sources:
                fb_data_entity.all_pubs.extend([i.pub_id for i in getattr(fb_data_entity, pub_source)])
            for prop_list in fb_data_entity.props_by_type.values():
                for prop in prop_list:
                    fb_data_entity.all_pubs.extend(prop.pubs)
            # FTA-232: deliberately NOT sorted. These are pub_ids, and hash(int) == int, so set
            # iteration is already stable across processes. reference_curies is built from this list
            # below, so sorting would reorder every entity's references for no determinism gain.
            fb_data_entity.all_pubs = list(set(fb_data_entity.all_pubs))
        return

    # Add methods to be run by map_fb_data_to_alliance() below.
    def map_data_provider_dto(self):
        """Return the DataProviderDTO for the FB data entity."""
        # Note - this method is depends on previous determination of fb_data_entity.curr_fb_symbol by synthesize_synonyms(), if applicable.
        self.log.info('Map data provider to Alliance object.')
        for fb_data_entity in self.fb_data_entities.values():
            if fb_data_entity.linkmldto is None:
                continue
            if self.datatype == 'genotype':
                referenced_curie = f'FB:{fb_data_entity.fb_curie}'
                page_area = self.page_area_conversion[self.datatype]
                display_name = fb_data_entity.name
            else:
                referenced_curie = f'FB:{fb_data_entity.uniquename}'
                if self.datatype in self.page_area_conversion.keys():
                    page_area = self.page_area_conversion[self.datatype]
                else:
                    page_area = self.datatype
                if fb_data_entity.curr_fb_symbol:
                    display_name = fb_data_entity.curr_fb_symbol
                else:
                    display_name = fb_data_entity.name
            # FTA-263: resolve against the Alliance resource descriptors; the data provider xref
            # is required, so keep the requested page area if nothing valid comes back and let
            # the resolver's report flag it, rather than emitting a DataProviderDTO with no xref.
            resolved_page_area = self.resolve_page_area('FB', page_area) or page_area
            dp_xref = agr_datatypes.CrossReferenceDTO('FB', referenced_curie, resolved_page_area, display_name).dict_export()
            fb_data_entity.linkmldto.data_provider_dto = agr_datatypes.DataProviderDTO(dp_xref).dict_export()
        return

    def map_secondary_ids(self, slot_name):
        """Return a list of Alliance SecondaryIdSlotAnnotationDTOs for a FlyBase entity."""
        self.log.info('Map secondary IDs to Alliance object.')
        for fb_data_entity in self.fb_data_entities.values():
            if fb_data_entity.linkmldto is None:
                continue
            secondary_id_dtos = []
            for secondary_id in fb_data_entity.alt_fb_ids:
                if self.testing:
                    self.log.debug(f"Entity Handler: map_secondary_ids {secondary_id}")
                sec_dto = agr_datatypes.SecondaryIdSlotAnnotationDTO(secondary_id, []).dict_export()
                secondary_id_dtos.append(sec_dto)
            sec_id_list = getattr(fb_data_entity.linkmldto, slot_name)
            sec_id_list.extend(secondary_id_dtos)
        return

    def map_pubs(self):
        """Add pub curies to a FlyBase entity."""
        self.log.info('Map pubs to Alliance object.')
        for fb_data_entity in self.fb_data_entities.values():
            if fb_data_entity.linkmldto is None:
                continue
            for pub_id in fb_data_entity.all_pubs:
                try:
                    fb_data_entity.linkmldto.reference_curies.append(self.bibliography[pub_id])
                except KeyError:
                    pass
            try:
                fb_data_entity.linkmldto.reference_curies.remove('FB:unattributed')
            except ValueError:
                pass
        return

    def map_xrefs(self):
        """Add a list of Alliance CrossReferenceDTO dicts to a FlyBase entity."""
        self.log.info('Map xrefs to Alliance object.')
        # Resource descriptor page area conversions.
        db_list = {}
        for fb_data_entity in self.fb_data_entities.values():
            if fb_data_entity.linkmldto is None:
                continue
            cross_reference_dtos = []
            # First, add FB xref (since FB xrefs in chado are not complete, just use the uniquename).
            if fb_data_entity.uniquename:
                if self.datatype == 'genotype':
                    curie = f'FB:{fb_data_entity.fb_curie}'
                else:
                    curie = f'FB:{fb_data_entity.uniquename}'
                display_name = curie
                if self.datatype in self.page_area_conversion.keys():
                    page_area = self.page_area_conversion[self.datatype]
                else:
                    page_area = self.datatype
                resolved_page_area = self.resolve_page_area('FB', page_area)
                if resolved_page_area is not None:
                    fb_xref_dto = agr_datatypes.CrossReferenceDTO('FB', curie, resolved_page_area, display_name).dict_export()
                    cross_reference_dtos.append(fb_xref_dto)
            # Second, add external xrefs.
            for xref in fb_data_entity.dbxrefs:
                # Build Alliance xref DTO
                if xref.dbxref.db.name not in self.fb_agr_db_dict:
                    if xref.dbxref.db.name not in db_list:
                        db_list[xref.dbxref.db.name] = 1
                    else:
                        db_list[xref.dbxref.db.name] += 1
                    continue
                prefix = self.fb_agr_db_dict[xref.dbxref.db.name]
                # FTA-263: a page area is only valid for a prefix whose Alliance resource
                # descriptor declares a page of that name. Ask for the data type page and let
                # the resolver fall back to "default", which is what external resources have.
                # A prefix the Alliance does not recognize is dropped: submitting it guarantees
                # the record is rejected, and the resolver's report names it for fixing in
                # fb_agr_db_dict.
                canonical_prefix = self.page_area_resolver.canonical_prefix(prefix)
                if canonical_prefix is None:
                    self.page_area_resolver.note_dropped_xref(prefix)
                    continue
                # The Alliance validates the literal prefix string, so submit its spelling:
                # "dgrc" is rejected where "DGRC" loads (FTA-263).
                prefix = canonical_prefix
                if xref.dbxref.db.name in self.fb_db_page_area_overrides:
                    # This db has its own Alliance resource page, whatever the data type is.
                    wanted_page_area = self.fb_db_page_area_overrides[xref.dbxref.db.name]
                elif self.datatype in self.page_area_conversion.keys():
                    wanted_page_area = self.page_area_conversion[self.datatype]
                else:
                    wanted_page_area = self.datatype
                page_area = self.resolve_page_area(prefix, wanted_page_area)
                if page_area is None:
                    continue
                # Clean up cases where the db prefix is redundantly included at the start of the dbxref.accession.
                redundant_prefix = f'{prefix}:'
                if xref.dbxref.accession.startswith(redundant_prefix):
                    cleaned_accession = xref.dbxref.accession.replace(redundant_prefix, '', 1)
                    # self.log.debug(f'Removed "{redundant_prefix}" from "{xref.dbxref.accession}" to give "{cleaned_accession}"')
                else:
                    cleaned_accession = xref.dbxref.accession
                redundant_postfix = '/tissue=All'
                # Cleanup case where url accession needs trimming specifically here '/tissue=All'
                if xref.dbxref.accession.endswith(redundant_postfix):
                    cleaned_accession = xref.dbxref.accession.replace(redundant_postfix, '')
                    # self.log.debug(f'Removed "{redundant_prefix}" from "{xref.dbxref.accession}" to give "{cleaned_accession}"')
                else:
                    cleaned_accession = xref.dbxref.accession
                curie = f'{prefix}:{cleaned_accession}'
                display_name = curie
                xref_dto = agr_datatypes.CrossReferenceDTO(prefix, curie, page_area, display_name).dict_export()
                cross_reference_dtos.append(xref_dto)

            fb_data_entity.linkmldto.cross_reference_dtos = cross_reference_dtos
        for dbname in db_list.keys():
            self.log.debug(f'XREFS: {dbname} missing from DB list found {db_list[dbname]} times')
        return

    def map_synonyms(self):
        """Generate name/synonym DTOs for an entity."""
        self.log.info('Map synonyms to Alliance object.')
        # First determine synonym slots available, if any.
        linkml_synonym_slots = {
            'symbol_bin': '_symbol_dto',
            'full_name_bin': '_full_name_dto',
            'systematic_name_bin': '_systematic_name_dto',
            'synonym_bin': '_synonym_dtos'
        }
        map_synonyms_required = False
        linkml_dto_attributes = self.agr_export_type().__dict__.keys()
        for dto_key in linkml_dto_attributes:
            for bin_type, bin_suffix in linkml_synonym_slots.items():
                if dto_key.endswith(bin_suffix):
                    linkml_synonym_slots[bin_type] = dto_key
                    self.log.debug(f'Map {bin_type} to LinkML DTO slot {dto_key} because it has suffix "{bin_suffix}".')
                    map_synonyms_required = True
        if map_synonyms_required is False:
            self.log.error(f'The map_synonyms() method has been incorrectly called for {self.datatype} objects.')
            return
        else:
            self.log.info(f'Have these linkml name dto slots to fill in: {linkml_synonym_slots.values()}')
        for fb_data_entity in self.fb_data_entities.values():
            if fb_data_entity.linkmldto is None:
                continue
            linkml_synonym_bins = {
                'symbol_bin': [],
                'full_name_bin': [],
                'systematic_name_bin': [],
                'synonym_bin': []
            }
            # Create NameSlotAnnotationDTO objects and sort them out.
            for syno_dict in fb_data_entity.synonym_dict.values():
                # Sort into current symbol, current fullname or synonym.
                name_dto = agr_datatypes.NameSlotAnnotationDTO(syno_dict['name_type_name'], syno_dict['format_text'],
                                                               syno_dict['display_text'], syno_dict['pub_curies']).dict_export()
                name_dto['internal'] = syno_dict['is_internal']
                if syno_dict['is_current'] is True and syno_dict['name_type_name'] in ['nomenclature_symbol', 'systematic_name']:
                    linkml_synonym_bins['symbol_bin'].append(name_dto)
                elif syno_dict['is_current'] is True and syno_dict['name_type_name'] == 'full_name':
                    linkml_synonym_bins['full_name_bin'].append(name_dto)
                else:
                    linkml_synonym_bins['synonym_bin'].append(name_dto)
                # Also add to current systematic name for current Dmel genes only.
                if syno_dict['name_type_name'] == 'systematic_name' and syno_dict['display_text'] == fb_data_entity.curr_anno_id:
                    if fb_data_entity.chado_obj.is_obsolete is False and fb_data_entity.org_abbr == 'Dmel':
                        linkml_synonym_bins['systematic_name_bin'].append(name_dto)
            # Review the linkml_synonym_bins for each fb_data_entity.
            # 1. Symbol.
            if len(linkml_synonym_bins['symbol_bin']) == 0:
                self.log.warning(f'No current symbols found for {fb_data_entity}: create a generic one.')
                generic_symbol_dto = agr_datatypes.NameSlotAnnotationDTO('nomenclature_symbol', fb_data_entity.name,
                                                                         sub_sup_sgml_to_html(sub_sup_to_sgml(fb_data_entity.name)), []).dict_export()
                setattr(fb_data_entity.linkmldto, linkml_synonym_slots['symbol_bin'], generic_symbol_dto)
            else:
                # An entity should have one current symbol, but the data can give several. Prefer the one that is
                # the entity's own name, and keep any others as synonyms rather than discarding them silently.
                symbol_dtos = linkml_synonym_bins['symbol_bin']
                chosen_index = 0
                for i, name_dto in enumerate(symbol_dtos):
                    if name_dto['format_text'] == fb_data_entity.name:
                        chosen_index = i
                        break
                setattr(fb_data_entity.linkmldto, linkml_synonym_slots['symbol_bin'], symbol_dtos[chosen_index])
                if len(symbol_dtos) > 1:
                    chosen_symbol = symbol_dtos[chosen_index]['format_text']
                    demoted_dtos = [i for n, i in enumerate(symbol_dtos) if n != chosen_index]
                    linkml_synonym_bins['synonym_bin'].extend(demoted_dtos)
                    multi_symbols = ', '.join([i['format_text'] for i in demoted_dtos])
                    self.log.warning(f'Found many current symbols for {fb_data_entity}: exporting "{chosen_symbol}" '
                                     f'and keeping these as synonyms: {multi_symbols}')
            # 2. Fullname.
            if len(linkml_synonym_bins['full_name_bin']) == 1:
                setattr(fb_data_entity.linkmldto, linkml_synonym_slots['full_name_bin'], linkml_synonym_bins['full_name_bin'][0])
            elif len(linkml_synonym_bins['full_name_bin']) > 1:
                multi_symbols = ', '.join([i['format_text'] for i in linkml_synonym_bins['full_name_bin']])
                self.log.warning(f'Found many current full_names for {fb_data_entity}: {multi_symbols}')
            # 3. Systematic name.
            if len(linkml_synonym_bins['systematic_name_bin']) == 0 and fb_data_entity.curr_anno_id and fb_data_entity.chado_obj.is_obsolete is False:
                self.log.warning(f'No current systematic names found for current annotated {fb_data_entity}: create a generic one.')
                sys_name_dto = agr_datatypes.NameSlotAnnotationDTO('systematic_name', fb_data_entity.curr_anno_id,
                                                                   fb_data_entity.curr_anno_id, []).dict_export()
                setattr(fb_data_entity.linkmldto, linkml_synonym_slots['systematic_name_bin'], sys_name_dto)
            elif len(linkml_synonym_bins['systematic_name_bin']) == 1:
                setattr(fb_data_entity.linkmldto, linkml_synonym_slots['systematic_name_bin'], linkml_synonym_bins['systematic_name_bin'][0])
            elif len(linkml_synonym_bins['systematic_name_bin']) > 1:
                multi_symbols = ', '.join([i['format_text'] for i in linkml_synonym_bins['systematic_name_bin']])
                self.log.warning(f'Found many current systematic_names for {fb_data_entity}: {multi_symbols}')
            # 4. Synonyms.
            setattr(fb_data_entity.linkmldto, linkml_synonym_slots['synonym_bin'], linkml_synonym_bins['synonym_bin'])
        return

    def convert_prop_to_note(self, fb_entity: fb_datatypes.FBDataEntity, fb_prop_type: str, agr_note_type: str):
        """Convert FlyBase entity props to Alliance notes and append them to a list.

        Args:
            fb_entity (FBDataEntity): A FB data entity that has a "props_by_type" dict (prop type-keyed lists of FBProps).
            fb_prop_type (str): The cvterm.name for the entity prop.
            agr_note_type (str): The Controlled Vocabulary Term name for the Alliance Note.

        Returns:
            Returns a list of NoteDTO.dict_export() dict entities.

        Notes:
            If the fb_prop_type given is recognized as an "internal" type of FlyBase prop, the output NoteDTO is set to internal.

        """
        internal_note_types = [
            'gene_summary_internal_notes',
            'GO_internal_notes',
            'gg_internal_notes',
            'hdm_internal_notes',
            'hh_internal_notes',
            'internal_notes',
            'internalnotes',
        ]
        # First, build text-keyed lists of pub_ids to allow for removal of redundant statements.
        text_keyed_props = {}
        # The final unique set of notes are added to this list.
        note_dtos = []
        # Skip cases where the fb_prop_type of interest is not present for a specific entity.
        if fb_prop_type not in fb_entity.props_by_type.keys():
            return note_dtos
        prop_list = fb_entity.props_by_type[fb_prop_type]
        for fb_prop in prop_list:
            # FTA-221: tolerate NULL/blank and uncleanable values instead of aborting the whole export.
            # A prop with no usable text yields no note, so skip it. Report the prop type and the prop
            # table primary key, so a curator can find the exact row to fix; a blank value has no text
            # to identify it by. props_by_type can hold Featureprop, Strainprop, Genotypeprop, etc., so
            # derive the pkey attribute from the mapped table name (as FBRelationship does).
            prop_table = getattr(type(fb_prop.chado_obj), '__tablename__', None)
            prop_id = getattr(fb_prop.chado_obj, f'{prop_table}_id', None) if prop_table else None
            free_text = self.clean_note_free_text(f'FB:{fb_entity.uniquename}', fb_prop.chado_obj.value,
                                                  prop_type=fb_prop_type, prop_id=prop_id)
            if free_text is None:
                continue
            if free_text not in text_keyed_props.keys():
                text_keyed_props[free_text] = []
            text_keyed_props[free_text].extend(fb_prop.pubs)
        for free_text, fb_prop_pub_ids in text_keyed_props.items():
            uniq_fb_prop_pub_ids = list(set(fb_prop_pub_ids))
            pub_curies = self.lookup_pub_curies(uniq_fb_prop_pub_ids)
            note_dto = agr_datatypes.NoteDTO(agr_note_type, free_text, pub_curies)
            if fb_prop_type in internal_note_types:
                note_dto.internal = True
            note_dtos.append(note_dto.dict_export())
        return note_dtos

    def map_entity_props_to_notes(self, mapping_dict_name):
        """Map entity props to Alliance notes."""
        self.log.info(f'Map "{self.datatype}" props to Alliance notes.')
        NOTE_TYPE_NAME = 0
        NOTE_SLOT_NAME = 1
        mapping_dict = getattr(self, mapping_dict_name)
        failures_before = len(self.internal_note_clean_failures)
        for fb_prop_type, note_specs in mapping_dict.items():
            entity_counter = 0
            prop_counter = 0
            agr_note_type_name = note_specs[NOTE_TYPE_NAME]
            agr_slot_name = note_specs[NOTE_SLOT_NAME]
            self.log.info(f'Map "{fb_prop_type}" "{self.datatype}" props to Alliance "{agr_note_type_name}" notes.')
            for entity in self.fb_data_entities.values():
                if entity.linkmldto is None:
                    continue
                agr_notes = self.convert_prop_to_note(entity, fb_prop_type, agr_note_type_name)
                agr_note_slot = getattr(entity.linkmldto, agr_slot_name)
                agr_note_slot.extend(agr_notes)
                if agr_notes:
                    entity_counter += 1
                prop_counter += len(agr_notes)
            self.log.info(f'For "{fb_prop_type}", mapped {prop_counter} props for {entity_counter} {self.datatype}s.')
        # FTA-221: surface uncleanable note props in the log. Without this the failures are collected
        # and never reported, since only the construct and cassette scripts emit the diagnostic TSV.
        new_failures = self.internal_note_clean_failures[failures_before:]
        if new_failures:
            self.log.warning(f'Skipped or kept unmodified {len(new_failures)} "{self.datatype}" note props that could not be cleaned.')
            type_tally = {}
            for failure in new_failures:
                key = f'{failure["prop_type"]}: {failure["error"]}'
                type_tally[key] = type_tally.get(key, 0) + 1
            for key in sorted(type_tally.keys()):
                self.log.warning(f'Uncleanable note props - {key} ({type_tally[key]} of them).')
            for failure in new_failures[:20]:
                self.log.warning(f'Uncleanable note prop: fb_id={failure["fb_id"]}, '
                                 f'prop_type={failure["prop_type"]}, prop_id={failure["prop_id"]}, error={failure["error"]}')
            if len(new_failures) > 20:
                self.log.warning(f'...and {len(new_failures) - 20} more; see the *_internal_note_clean_failures.tsv for the full list.')
        return

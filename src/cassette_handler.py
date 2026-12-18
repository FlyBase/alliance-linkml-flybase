"""Module:: cassette_handler.

Synopsis:
    A data handler that exports FlyBase data for cassette to Alliance
    TransgenicTool LinkML objects.

Author(s):
    Ian Longden ilongden@morgan.harvard.edu

"""

from logging import Logger
from os import getenv
import copy
from sqlalchemy.orm import aliased
from harvdev_utils.char_conversions import sub_sup_sgml_to_html
from harvdev_utils.reporting import (
    Cv, Cvterm, Feature, Featureloc, Featureprop, FeaturepropPub, FeatureRelationship,
    FeatureRelationshipPub
)
import agr_datatypes
import fb_datatypes
from feature_handler import FeatureHandler


class CassetteHandler(FeatureHandler):
    """This object gets, synthesizes and filters cassette data for export."""
    def __init__(self, log: Logger, testing: bool):
        """Create the CassetteHandler object."""
        super().__init__(log, testing)
        self.datatype = 'cassette'
        self.fb_export_type = fb_datatypes.FBCassette
        self.agr_export_type = agr_datatypes.CassetteDTO
        self.primary_export_set = 'cassette_ingest_set'
        self.incremental_update = False
        # Additional export sets.
        self.cassette_tool_associations = []
        self.cassette_genomic_entity_associations = []
        self.cassette_str_associations = []
        self.cassette_cassette_rels = {}
        # Anonymous cassette export sets. The source list, anon_cassette_data, stays a class
        # attribute: receive_anon_cassette_data() rebinds it wholesale, so it is not shared state.
        self.anon_cassettes = []
        self.anon_cassette_tool_associations = []
        self.anon_cassette_genomic_entity_associations = []
        self.anon_cassette_str_associations = []
        # FTA-88: rescue regions ("partof" the cassette FBal), keyed by cassette feature_id.
        self.cassette_rescue_regions = {}
        # NOTE: We have general alleles in here too so we can check we only get the casssettes here.
    #       Also Cassettes are in the Allele code to check we only get these once.
    test_set = {
        'FBal0386858': 'SppL[CR70402-TG4.1]',   # Insertion allele superceded by FBti0226866 (superseded_by_at_locus_insertion).
        'FBal0386745': 'Scer_GAL4[SppL...]',    # Insertion allele superceded by FBti0226866 too (superseded_by_at_locus_insertion).
        'FBal0137236': 'gukh[142]',             # Insertion allele superceded by FBti0000040 (superseded_by_at_locus_insertion).
        'FBal0137618': 'Xrp1[142]',             # Insertion allele superceded by FBti0000040 too (superseded_by_at_locus_insertion).
        'FBal0036007': 'wg[en11]',              # Insertion allele superceded by FBti0002065 (superseded_by_at_locus_insertion).
        'FBal0018482': 'wg[1]',                 # X-ray mutation.
        'FBal0015148': 'Sb[Spi]',               # point mutation.
        'FBal0043981': 'Ecol_lacZ[en-14]',      # Has an allele full name. Relationship to ARG has no pub support, superceded by FBti0002067.
        'FBal0279489': 'Scer_GAL4[how-24B]',    # Has a 2o ID, superceded by FBti0150063.
        'FBal0000010': 'alphaTub67C[3]',        # Has semidominant annotation from single locus homozygous genotype.
        'FBal0403680': 'Atg8a[3-31]',           # Has recessive annotation from single locus homozygous genotype.
        'FBal0011189': 'sti[1]',                # Has recessive annotation from single locus hemizygous genotype over a deficiency.
        'FBal0007942': '18w[00053]',            # Has recessive annotation from single locus unspecified zygosity genotype.
        'FBal0015410': 'sei[2]',                # Has codominant annotation from single locus unspecified zygosity genotype.
        'FBal0198096': 'tal[1]',                # Allele of internal type gene tal (gene_with_polycistronic_transcript).
        'FBal0048226': 'Dmau_w[a23]',           # Non-Dmel allele related to non-Dmel insertion, superceded by FBti0014970 (superseded_by_at_locus_insertion).
        'FBal0011649': 'Dsim_Lhr[1]',           # Non-Dmel classical allele.
        'FBal0290956': 'Csas[21]',              # curator error: in vitro only in fb_2025_05, fixed for fb_2026_01
                                                # (now is classical allele reported_as_itself)
        # cassette FBal that are associated_with at least one FBtp (corresponding FBtp are in construct_handler test set
        'FBal0055793': 'wg[UAS.Tag:HA]',        # Allele is directly related to a construct, superceded by FBti0256568 (superseded_by_transgnc_insertions).
        'FBal0043132': 'Hsap_MAPT[UAS.cAa]',    # Transgenic, superceded by FBti0000969, FBti0249419 (superseded_by_transgnc_insertions).
        'FBal0062057': 'Scer_CDC42[V12.hs]',    # Transgenic, superceded by FBti0012506, FBti0249909 (superseded_by_transgnc_insertions).
        'FBal0198528': 'Pi4KIIalpha[GD9857]',   # Transegnic, superceded by four FBti (superseded_by_transgnc_insertions).
        'FBal0322755': 'Mcm3[+tBa]',                   # cassette main type
        'FBal0322754': 'flfl[DeltaRanBD.UAS.Venus]',
        'FBal0296109': 'sSemp1[R41G.UAS]',
        'FBal0193766': 'Gr63a[UAS.cJa]',
        'FBal0239883': 'sd[RNAi.N.UAS]',
        'FBal0000531': 'Amy-p[IX]',
        'FBal0028742': 'Act88F[E334K]',
        # These four are "has_reg_region" to a regulatory_region FBsf, NOT to an STR FBsf, so they
        # stay CassetteComponentSlotAnnotationDTO free text (FTA-224). The STR cases are the
        # "encodes_tool" ones noted further down.
        'FBal0045138': 'Sry-delta[SDL1.lacZ]',                 # has_reg_region FBsf0000435464 (regulatory_region).
        'FBal0193109': r'Avic\GFP[EGFP.rho.PE.Tag:NLS(tra)]',  # has_reg_region FBsf0000435293 (regulatory_region).
        'FBal0250846': r'Scer\GAL4[GMR24E03]',                 # has_reg_region FBsf0000162916 (regulatory_region).
        'FBal0041313': r'Ecol\lacZ[eve.1.55] ',                # has_reg_region FBsf0000921192 (regulatory_region).
        'FBal0083005': 'dlg1[DeltaSH3.UAS.Tag:FLAG]',  # two refs for same tagged_with (FBrf0099758, FBrf0130114),
                                                       # only one for has_reg_region (tool) (FBrf0099758)
        'FBal0137284': 'cic[Tag:HA]',  # single tagged_with (FBrf0144844, FBrf0180201), single has_reg_region (gene) (FBrf0144844, FBrf0180201)
        'FBal0144698': 'PGRP-LE[UAS.Tag:FLAG]',   # single tagged_with (FBrf0152317, FBrf0212747),
                                                  # two has_reg_region (tool) (UAS = FBrf0212747, UASt = FBrf0152317)
        'FBal0151333': 'wg[PE4.UAS.cCa.Tag:HA]',  # single also_carries (FBrf0173223), single tagged_with (FBrf0167661, FBrf0173223),
                                                  # two has_reg_region (tool) (UAS = FBrf0173223, UASt = FBrf0167661)
        'FBal0137561': r'Crei\I-CreI[hs.PR]',  #
        'FBal0404843': r'Hsap\CGA[UAS.cLa]',  #
        'FBal0401141': r'Zzzz\VHH[deGradFP.UAS]',  #
        'FBal0051685': r'csw[CS.hs.2sev]',  # Has 2 props
        'FBal0028848': 'Adh[LsBbbf2]',  # examples of using alleleof to get FBrf
        'FBal0033313': 'Abd-B[Fab7.tHa]',
        'FBal0104158': r'Ecol\lacZ[ftz.GFP]',  # Multiple encodes (for now)
        'FBal0191435': r'Avic\GFP[SCAT3.UAS]',  # uses_tool (multiple?)
        'FBal0241325': r'SREBP[GAL4::VP16]',     # uses tool
        'FBal0065588': 'wg[UAS.cHa.Tag:HA]',     # associated_with FBtp0008631
        'FBal0096631': 'wg[FRT.hs.2sev]',     # associated_with FBtp0010648
        'FBal0365508': r'Hsap\HTT[Q97.S13D.ex1.UAS.mCherry]',     # associated_with FBtp0145675
        'FBal0034670': 'ftz[+t10.8]',     # associated_with FBtp0000074
        'FBal0032692': 'sev[S11.Tag:MYC]',     # associated_with FBtp0000326
        'FBal0392814': r'Scer\GAL4[lush.3]',     # associated_with FBtp0161516
        'FBal0250108': r'Scer\GAL4[GMR16C10]',     # associated_with FBtp0057873
        # The "encodes_tool"-to-STR-FBsf cases: these are the ones that become a
        # CassetteStrAssociationDTO rather than free text (FTA-227/FTA-228).
        'FBal0210886': 'wg[GD5007]',     # associated_with FBtp0032215; encodes_tool FBsf0000074798 (RNAi_reagent).
        'FBal0209903': 'lbe[GD4157]',     # associated_with FBtp0031452; encodes_tool FBsf0000074310 (RNAi_reagent).
        'FBal0365146': 'wg[TOE.GS00055]',     # associated_with FBtp0145396; encodes_tool two sgRNA FBsf.
        'FBal0365030': 'Alp9[TKO.GS00469]',     # associated_with FBtp0145394; encodes_tool FBsf0000910692 (sgRNA).
        'FBal0365029': 'Alp10[TKO.GS00469]',     # associated_with FBtp0145394; encodes_tool FBsf0000910691 (sgRNA).
        'FBal0392014': r'Equa\eqFP578[TagRFP.UAS.Tag:TM(hPDGFRB)]',     # associated_with FBtp0161256
        'FBal0392013': r'Avic\GFP[G-CEPIA1.UAS.Tag:TM(hPDGFRB)]',     # associated_with FBtp0161256
        'FBal0343941': r'Scer\RCR1[UAS.Tag:MYC]',     # associated_with FBtp0131348
        'FBal0089771': r'Cele\ced-3[UAS.cSa]',     # associated_with FBtp0001650
        'FBal0093510': r'Drer\nkx2.7[hs.PP]',     # associated_with FBtp0010091
        'FBal0058013': r'Xlae\hes1.L[hb.PD]',     # associated_with FBtp0007421
        'FBal0097215': r'Mmus\Cd8a[UAS.cLa.EGFP]',     # associated_with FBtp0002652
        'FBal0042665': r'Rnor\Map2[UAS.cAa]',     # associated_with FBtp0001429
        'FBal0373959': r'SARS-CoV-2\nsp13[UAS.cBa]',     # associated_with FBtp0150381
        'FBal0345201': 'scw[sgRNA.flySAM2.0]',     # associated_with FBtp0132292
        'FBal0015104': 'ry[2216-547]',     # associated_with FBtp0001493
        'FBal0028726': 'SP[c.Yp1.hs]',     # associated_with FBtp0001458
        'FBal0030319': 'Sxl[F1.hs]',     # associated_with FBtp0000904
        'FBal0040493': r'Scer\GAL4[wB]',     # associated_with FBtp0000352
        'FBal0041861': r'Ecol\lacZ[P\T.A92]',     # associated_with FBtp0000154
        'FBal0041862': r'Ecol\lacZ[P\T.A92a]',     # associated_with FBtp0000157
        # cassette FBal that are not associated_with and FBtp (typicaly act as selectable marker
        'FBal0212171': r'Avic\GFP[UAS.FRT1]',       # in vitro only
        'FBal0392043': r'Avic\GFP[EYFP.3xP3.cUa]',  # in vitro only
        'FBal0028610': 'w[+mC]',                    # Has a secondary identifier to test
        # FTA-88: ARG cassettes with a rescue_region component.
        'FBal0240372': 'Crag[+t12.4]',              # associated_with an FBtp; one rescue region with a "comment".
        'FBal0093424': 'Dredd[+tCa]',               # associated_with an FBtp; one rescue region with a "comment".
        'FBal0040113': 'w[+t10.7]',                 # in vitro only; one rescue region.
    }

    cassette_prop_to_note_mapping = {
        'aminoacid_rep': ('summary', 'note_dtos'),
        'molecular_info': ('summary', 'note_dtos'),
        'nucleotide_sub': ('summary', 'note_dtos'),
        # At the moment, just for code development. (line below)
        # 'internal_notes': ('internal_note', 'note_dtos'),
    }
    cassette_associations = []  # Should delete this one later
    # cassette_component_free_text_associations = []
    # Anonymous cassette data (populated via receive_anon_cassette_data).
    anon_cassette_data = []

    # FTA-224: the feature.type values that make an FBsf a sequence targeting reagent.
    STR_SEQFEAT_TYPES = ('RNAi_reagent', 'sgRNA')

    # FTA-88: rescue regions (SO "rescue_region", a kind of reagent) are exported as free-text
    # components of the ARG cassette they are "partof". The relation term is not yet confirmed
    # by the Alliance (the documented terms are expresses, is_regulated_by and targets), so the
    # whole step is gated by ADD_CASS_RESCUE_REGIONS=YES.
    RESCUE_REGION_RELATION = 'contains'

    def _export_rescue_regions(self):
        """Whether rescue regions should be exported as cassette components (FTA-88)."""
        return getenv('ADD_CASS_RESCUE_REGIONS', None) == 'YES'

    def _export_str_assocs(self):
        """Whether cassette-STR components should be exported as CassetteStrAssociationDTOs.

        Gated by ADD_CASS_TO_CONSTRUCT=YES like the rest of the cassette pipeline, so that
        ungated runs keep emitting the pre-FTA-223 free-text components unchanged.
        """
        return getenv('ADD_CASS_TO_CONSTRUCT', None) == 'YES'

    def _is_str_seqfeat(self, feature):
        """Whether a feature_lookup entry is an STR FBsf (FTA-224).

        Args:
            feature (dict): A self.feature_lookup entry, which carries the feature.type
                cvterm name under "type". All FBsf are in the lookup with their real type,
                since feature_subtypes['seqfeat'] applies no type restriction.

        """
        return feature['uniquename'].startswith('FBsf') and feature['type'] in self.STR_SEQFEAT_TYPES

    def get_general_data(self, session):
        """Extend the method for the CassetteHandler."""
        super().get_general_data(session)
        self.build_bibliography(session)
        self.build_organism_lookup(session)
        self.build_cvterm_lookup(session)
        self.build_feature_lookup(session, feature_types=['cassette', 'construct', 'allele', 'tool', 'gene', 'seqfeat'])

    def get_entities(self, session, **kwargs):
        """Extend the method for the CassetteHandler."""
        reference_set = False
        if 'reference' in kwargs.keys() and kwargs['reference'] is True:
            reference_set = True
            self.incremental_update = True

        # Get the main set of cassettes
        self.get_main_entities(session, reference_set)
        # Get in vitro set of cassettes
        self.add_in_vitro_allele_entries(session, reference_set)

        if self.testing:
            # sanity check of making sure ALL test data is in the entries.
            unique_names = {}
            # generate dict of uniquename in fb_data_entities
            for entity_id in self.fb_data_entities:
                unique_names[self.fb_data_entities[entity_id].uniquename] = entity_id
            # Are all test examples in the fb_data_entities
            for name, _ in self.test_set.items():
                if name not in unique_names:
                    self.log.error(f"Missing {name} in fb_data_entities. Must be a construct, hopefully.")
            # Are all fb_data_entities in the test set
            for entity_id, entity in self.fb_data_entities.items():
                if entity.uniquename not in self.test_set:
                    self.log.error(f"Missing {entity.uniquename} in test set, could have extras?")

    def add_in_vitro_allele_entries(self, session, reference_set):
        """Extend list of entities."""
        self.log.info('Add entities for alleles having "in vitro construct" annotations.')
        counter = 0
        results = self.get_cassettes_in_vitro_entries(session)
        for result in results:
            pkey_id = getattr(result, 'feature_id')
            if reference_set is True:
                self.fb_reference_entity_ids.append(pkey_id)
            else:
                if pkey_id not in self.fb_data_entities:
                    self.fb_data_entities[pkey_id] = self.fb_export_type(result)
                    counter += 1
        if reference_set is True:
            self.log.info(f'Found {counter} FlyBase {self.datatype} in vitro entities in reference chado instance not in main set.')
        else:
            self.log.info(f'Found {counter} FlyBase {self.datatype} in vitro entities in chado not in main set.')

    def get_main_entities(self, session, reference_set):
        """Get simple FlyBase cassette/allele data entities.

        So Subject FBal linked to
           Object FBtp  linked via
           Cvterm 'associated_with'
        Args:
            session (Session): SQLAlchemy session for the query.
            reference_set (bool): If True, retrieves only non-obsolete objects from
                              a previous reference database; for incremental
                              updates.

        """
        if self.datatype in self.feat_type_export.keys():
            chado_type = 'feature'
        else:
            chado_type = self.datatype

        pkey_name = f'{chado_type}_id'
        self.log.info(f'Have this primary_key name: {pkey_name}')
        counter = 0
        results = self.get_cassette_main_entities(session, reference_set)
        for result in results:
            pkey_id = getattr(result, pkey_name)
            if self.testing:
                self.log.debug(f"Cassette entities: {pkey_id}: {result}")
            if reference_set is True:
                self.fb_reference_entity_ids.append(pkey_id)
            else:
                self.fb_data_entities[pkey_id] = self.fb_export_type(result)
            counter += 1
        if reference_set is True:
            self.log.info(f'Found {counter} FlyBase {self.datatype} main entities in reference chado instance.')
        else:
            self.log.info(f'Found {counter} FlyBase {self.datatype} main entities in chado.')

    def map_fb_data_to_alliance(self):
        """Extend the method for the GeneHandler."""
        super().map_fb_data_to_alliance()
        self.map_cassette_basic()
        self.map_synonyms()
        self.map_tool_uses()
        self.map_data_provider_dto()
        self.map_entity_props_to_notes('cassette_prop_to_note_mapping')
        # self.map_xrefs()    # CassetteDTO lacks cross_reference_dtos attribute (as ConstructDTO does).
        self.map_secondary_ids('secondary_identifiers')
        self.map_cassette_associations()
        self.map_cassette_rescue_regions()
        self.map_cassette_internal_notes_fallback()
        # Cascade chado-obsolete -> internal=True (matches every other handler).
        self.flag_internal_fb_entities('fb_data_entities')

    def map_cassette_rescue_regions(self):
        """Map rescue regions to free-text cassette components (FTA-88).

        The Alliance has no class for a genomic rescue fragment, so a rescue region cannot be
        referenced by ID: it goes out as a CassetteComponentSlotAnnotationDTO on its cassette,
        with its location and comments as notes. The symbol always carries the "rescue-" prefix,
        which pre-retrofit names lack, so the output is the same before and after the retrofit.
        """
        if not self.cassette_rescue_regions:
            return
        self.log.info('Map rescue regions to cassette components.')
        counter = 0
        for cassette_id, rescue_regions in self.cassette_rescue_regions.items():
            cassette = self.fb_data_entities[cassette_id]
            if cassette.linkmldto is None:
                continue
            for rr in rescue_regions:
                if not rr['name']:
                    self.log.warning(f'Skipping a rescue region of {cassette} that has no name.')
                    continue
                symbol = rr['name']
                if not symbol.startswith('rescue-'):
                    symbol = f'rescue-{symbol}'
                taxon_text = self.organism_lookup[rr['organism_id']]['full_species_name']
                taxon_curie = self.organism_lookup[rr['organism_id']]['taxon_curie']
                pub_curies = self.lookup_pub_curies(rr['pub_ids'])
                component_dto = agr_datatypes.CassetteComponentSlotAnnotationDTO(
                    self.RESCUE_REGION_RELATION, sub_sup_sgml_to_html(symbol), taxon_curie, taxon_text, pub_curies)
                for location in sorted(rr['locations']):
                    location_note = agr_datatypes.NoteDTO('comment', f'Genomic location (R6): {location}', [])
                    component_dto.note_dtos.append(location_note.dict_export())
                for comment in rr['comments']:
                    free_text = self.clean_note_free_text(f'FB:{cassette.uniquename}', comment['text'],
                                                          prop_type='comment', prop_id=comment['prop_id'])
                    if free_text is None:
                        continue
                    comment_note = agr_datatypes.NoteDTO('comment', free_text,
                                                         self.lookup_pub_curies(comment['pub_ids']))
                    component_dto.note_dtos.append(comment_note.dict_export())
                cassette.linkmldto.cassette_component_dtos.append(component_dto.dict_export())
                counter += 1
        self.log.info(f'Mapped {counter} rescue regions to cassette components.')
        return

    def map_cassette_internal_notes_fallback(self):
        """FTA-211: route cassette FBal internal_notes that cannot be mapped to a Construct onto the Cassette.

        A note's FBrf is "matched" when the cassette FBal has an associated_with link to an FBtp carrying
        that same FBrf; those notes are added to the Construct by the ConstructHandler. Any note FBrf with
        no such link - plus notes that carry no FBrf at all - falls back to the Cassette so data is not
        lost. Each fallback (note text, FBrf) becomes one internal_note with that FBrf as its pub_curie.
        Gated by ADD_CASS_TO_CONSTRUCT=YES, matching the ConstructHandler's cassette routing.
        """
        dump_cass_assoc = getenv('ADD_CASS_TO_CONSTRUCT', None)
        if not (dump_cass_assoc and dump_cass_assoc == 'YES'):
            return
        self.log.info('FTA-211: map fallback internal_notes onto cassettes.')
        counter = 0
        for cassette in self.fb_data_entities.values():
            if cassette.linkmldto is None:
                continue
            if 'internal_notes' not in cassette.props_by_type.keys():
                continue
            # Union of FBrf pub_ids across this FBal's associated_with -> construct links.
            assoc_rels = cassette.recall_relationships(
                self.log, entity_role='subject', rel_types='associated_with', rel_entity_types='construct')
            assoc_pub_ids = set()
            for rel in assoc_rels:
                assoc_pub_ids.update(rel.pubs)
            note_keys = set()
            for fb_prop in cassette.props_by_type['internal_notes']:
                free_text = self.clean_note_free_text(f'FB:{cassette.uniquename}', fb_prop.chado_obj.value)
                note_pub_ids = set(fb_prop.pubs)
                if note_pub_ids:
                    # Fall back only the FBrf(s) with no matching associated_with -> construct link.
                    for pub_id in note_pub_ids - assoc_pub_ids:
                        note_key = (free_text, pub_id)
                        if note_key in note_keys:
                            continue
                        note_keys.add(note_key)
                        note_dto = agr_datatypes.NoteDTO(
                            'internal_note', free_text, self.lookup_pub_curies([pub_id]))
                        note_dto.internal = True
                        cassette.linkmldto.note_dtos.append(note_dto.dict_export())
                        counter += 1
                else:
                    # No FBrf at all - cannot route to a Construct; keep on the Cassette (no evidence).
                    note_key = (free_text, None)
                    if note_key in note_keys:
                        continue
                    note_keys.add(note_key)
                    note_dto = agr_datatypes.NoteDTO('internal_note', free_text, [])
                    note_dto.internal = True
                    cassette.linkmldto.note_dtos.append(note_dto.dict_export())
                    counter += 1
        self.log.info(f'FTA-211: added {counter} fallback internal_note(s) to cassettes.')
        return

    def map_secondary_ids(self, slot_name):
        """Return a list of Alliance SecondaryIdSlotAnnotationDTOs for a FlyBase entity."""
        self.log.info('Map secondary IDs to Alliance object.')
        for fb_data_entity in self.fb_data_entities.values():
            if fb_data_entity.linkmldto is None:
                continue
            secondary_id_dtos = []
            for secondary_id in fb_data_entity.alt_fb_ids:
                secondary_id_dtos.append(secondary_id)
            sec_id_list = getattr(fb_data_entity.linkmldto, slot_name)
            sec_id_list.extend(secondary_id_dtos)
        return

    # Add methods to be run by map_fb_data_to_alliance() below.
    def map_cassette_basic(self):
        """Map basic FlyBase transgenic cassette data to the Alliance LinkML object."""
        self.log.info('Map basic cassette info to Alliance object.')
        for cass in self.fb_data_entities.values():
            agr_cass = self.agr_export_type()
            agr_cass.obsolete = cass.chado_obj.is_obsolete
            agr_cass.primary_external_id = f'FB:{cass.uniquename}'
            cass.linkmldto = agr_cass

    def get_datatype_data(self, session):
        """Extend the method for the CassetteHandler."""
        super().get_datatype_data(session)
        self.get_entities(session)
        self.get_entityprops(session)
        self.get_entity_cvterms(session)
        self.get_entity_pubs(session)
        self.get_entity_synonyms(session)
        # FB (non-current) xrefs only: these supply alt_fb_ids for the "secondary_identifiers" export.
        # get_entity_xrefs() is deliberately not called - external xrefs would have nowhere to go, since
        # CassetteDTO has no cross_reference_dtos attribute (see the commented map_xrefs above).
        self.get_entity_fb_xrefs(session)
        self.get_entity_relationships(session, 'subject')
        self.get_cassette_rescue_regions(session)

    def get_cassette_rescue_regions(self, session):
        """Get the rescue regions that are "partof" the cassettes (FTA-88).

        This must work on chado before and after the FTA-88 retrofit. Before it, a rescue
        region's uniquename and name are the allele symbol (e.g., "Crag[+t12.4]") and its
        "comment" props are in the "GenBank feature qualifier" CV. After it, the uniquename is
        an FBsf ID, the name has a "rescue-" prefix, and the props are in the "property type"
        CV. So rescue regions are found by feature.type and relationship alone (no FBsf
        regex, no feature_lookup), and props are matched by cvterm name only.
        """
        if not self._export_rescue_regions():
            self.log.info('ADD_CASS_RESCUE_REGIONS not set to "YES"; not exporting rescue regions.')
            return
        self.log.info('Get rescue regions that are "partof" cassettes.')
        self.get_chr_info(session)
        rescue_region = aliased(Feature, name='rescue_region')
        allele = aliased(Feature, name='allele')
        rr_type = aliased(Cvterm, name='rr_type')
        rel_type = aliased(Cvterm, name='rel_type')
        filters = (
            rescue_region.is_obsolete.is_(False),
            rr_type.name == 'rescue_region',
            Cv.name == 'SO',
            rel_type.name == 'partof',
            allele.is_obsolete.is_(False),
            allele.uniquename.op('~')(self.regex['allele']),
        )
        if self.testing:
            filters += (allele.uniquename.in_((self.test_set.keys())), )
        results = session.query(FeatureRelationship.feature_relationship_id, allele.feature_id,
                                rescue_region.feature_id, rescue_region.name, rescue_region.organism_id).\
            select_from(FeatureRelationship).\
            join(rescue_region, (rescue_region.feature_id == FeatureRelationship.subject_id)).\
            join(rr_type, (rr_type.cvterm_id == rescue_region.type_id)).\
            join(Cv, (Cv.cv_id == rr_type.cv_id)).\
            join(rel_type, (rel_type.cvterm_id == FeatureRelationship.type_id)).\
            join(allele, (allele.feature_id == FeatureRelationship.object_id)).\
            filter(*filters).\
            distinct()
        rr_by_id = {}    # rescue region feature_id-keyed dicts.
        rel_ids = {}     # feature_relationship_id-keyed rescue region dicts.
        found_counter = 0
        non_cassette_counter = 0
        for rel_id, allele_id, rr_id, rr_name, organism_id in results:
            found_counter += 1
            if allele_id not in self.fb_data_entities:
                non_cassette_counter += 1
                continue
            rr_dict = {
                'name': rr_name,
                'organism_id': organism_id,
                'pub_ids': [],
                'comments': [],    # Dicts with "text" and "pub_ids".
                'locations': [],   # Strings like "2L:123..456".
            }
            rr_by_id[rr_id] = rr_dict
            rel_ids[rel_id] = rr_dict
            self.cassette_rescue_regions.setdefault(allele_id, []).append(rr_dict)
        self.log.info(f'Found {found_counter} current rescue regions "partof" current alleles; '
                      f'{non_cassette_counter} skipped because the allele is not an exported cassette.')
        if not rr_by_id:
            return
        # Pubs for the rescue region-allele relationships.
        rel_pub_results = session.query(FeatureRelationshipPub.feature_relationship_id, FeatureRelationshipPub.pub_id).\
            filter(FeatureRelationshipPub.feature_relationship_id.in_((rel_ids.keys()))).\
            distinct()
        for rel_id, pub_id in rel_pub_results:
            rel_ids[rel_id]['pub_ids'].append(pub_id)
        # Chromosomal locations.
        floc_results = session.query(Featureloc).\
            filter(Featureloc.feature_id.in_((rr_by_id.keys())),
                   Featureloc.srcfeature_id.in_((self.chr_dict.keys()))).\
            distinct()
        for floc in floc_results:
            strand = {1: '+', -1: '-'}.get(floc.strand, '')
            location = f'{self.chr_dict[floc.srcfeature_id]}:{floc.fmin + 1}..{floc.fmax}{strand}'
            rr_by_id[floc.feature_id]['locations'].append(location)
        # "comment" props, in either CV (see docstring). "evidence" is deliberately not exported:
        # it is uninformative, since rescue regions usually all have the same value.
        prop_type = aliased(Cvterm, name='prop_type')
        prop_results = session.query(Featureprop.featureprop_id, Featureprop.feature_id, Featureprop.value).\
            select_from(Featureprop).\
            join(prop_type, (prop_type.cvterm_id == Featureprop.type_id)).\
            filter(Featureprop.feature_id.in_((rr_by_id.keys())),
                   prop_type.name == 'comment').\
            distinct()
        comments_by_prop_id = {}
        for prop_id, rr_id, value in prop_results:
            if not value:
                continue
            comment = {'text': value, 'prop_id': prop_id, 'pub_ids': []}
            comments_by_prop_id[prop_id] = comment
            rr_by_id[rr_id]['comments'].append(comment)
        if comments_by_prop_id:
            prop_pub_results = session.query(FeaturepropPub.featureprop_id, FeaturepropPub.pub_id).\
                filter(FeaturepropPub.featureprop_id.in_((comments_by_prop_id.keys()))).\
                distinct()
            for prop_id, pub_id in prop_pub_results:
                comments_by_prop_id[prop_id]['pub_ids'].append(pub_id)
        self.log.info(f'Got {len(rr_by_id)} rescue regions for {len(self.cassette_rescue_regions)} cassettes, '
                      f'with {len(comments_by_prop_id)} "comment" props.')
        return

    def cassette_dto_type(self, feature):
        """Derive association type from the feature."""
        assoc_type = 'component_free_text'
        # logic to decide which type of Alliance DTO object to use
        if feature["uniquename"].startswith('FBto'):  # cassette component is a TransgenicTool (FBid is a FBto):
            assoc_type = 'tool_association'

        elif feature["uniquename"].startswith('FBsf'):  # cassette component is a seqfeat (FBid is a FBsf):
            # Keep this default even though it is not changing the type: once we start submitting
            # non-STR FBsf features these become a CassetteGenomicEntityAssociationDTO.
            assoc_type = 'component_free_text'
            # FTA-227: STR FBsf (feature.type of RNAi_reagent or sgRNA) are submitted as
            # SequenceTargetingReagents, so their cassette components become a
            # CassetteStrAssociationDTO instead of inline free text.
            if self._is_str_seqfeat(feature) and self._export_str_assocs():
                assoc_type = 'str_association'

        elif feature["uniquename"].startswith('FBgn'):  # cassette component is a gene (FBid is a FBgn):
            assoc_type = 'genomic_entity_association'
            # if the gene is from another Alliance MOD species AND
            # there is an unambigous mapping of the FBgn to a single Alliance MOD curie:
            #    unless the gene is typically_used_as_tool:
            #    type = 'genomic_entity_association'
            #    # replace the original obj_curie with the single Alliance MOD curie to use
            #      when the genomic_entity_association is made later
            #    obj_curie = the single Alliance MOD curie
            # else:
            #    if the gene is being exported to the Alliance:
            #        unless the gene is being submitted as 'internal':
            #            type = 'genomic_entity_association'
        return assoc_type

    def map_tool_uses(self):
        """Map tool_uses.

        Create one CassetteUseSlotAnnotationDTO per FBcv term, with only
        the pubs that give evidence for that specific term.
        """
        data_key = 'tool_uses'
        for cassette in self.fb_data_entities.values():
            if data_key not in cassette.prop_data.keys():
                continue
            if not cassette.prop_data[data_key]:
                continue
            # Group pubs by FBcv accession.
            accession_to_pubs = {}
            for prop in cassette.prop_data[data_key]:
                accession = prop['accession']
                if accession not in accession_to_pubs:
                    accession_to_pubs[accession] = set()
                # FTA-288: keep the term, but never cite an excluded (sequence record) pub.
                if self.is_excluded_fbrf(prop['pub']):
                    continue
                accession_to_pubs[accession].add(f"FB:{prop['pub']}")
            # Create one DTO per FBcv term.
            for accession, pub_curies in accession_to_pubs.items():
                use_curies = [f'FBcv:{accession}']
                slot_dto = agr_datatypes.CassetteUseSlotAnnotationDTO(
                    list(pub_curies), use_curies).dict_export()
                cassette.linkmldto.cassette_use_dtos.append(slot_dto)

    def get_comp_type_curies(self, fb_data_entity):
        """Get component_type_curies."""
        component_type_curies = []
        data_key = 'transgenic_product_class'
        if data_key in fb_data_entity.prop_data.keys():
            for prop in fb_data_entity.prop_data[data_key]:
                component_type_curies.append(f"{prop['type']}:{prop['accession']}")
        return component_type_curies

    # Elaborate on query_chado_and_export() for the CassetteHandler.
    def query_chado_and_export(self, session):
        """Elaborate on query_chado_and_export method for the CassetteHandler."""
        super().query_chado_and_export(session)
        self.generate_export_dict(self.cassette_str_associations,
                                  'cassette_str_association_ingest_set')
        self.generate_export_dict(self.cassette_genomic_entity_associations,
                                  'cassette_genomic_entity_association_ingest_set')
        self.generate_export_dict(self.cassette_tool_associations,
                                  'cassette_transgenic_tool_association_ingest_set')

    def lookup_expresses_pub_curies(self, entity, rel):
        """Lookup pub curies for those that uses expresses."""
    #  A. 'expresses' association where is NO encodes_tool feature_relationship
    #    (i.e. the bit that starts "if entity.uniquename not in encoded.keys()"
    #     use this logic in this order.
    #
    #
    # 1. if there are component_type_curies for the cassette FBal,
    #    use the pubs associated with the component_type_curies
    #
    #  1a. in this loop, do an additional check
    #
    #     - if the number of component_type_curies > 1 AND
    #       the total number of pubs associated with all of the component_type_curies > 1
    #       leave the pub_curies blank and write a log message (**see note below)
    #
    #     - otherwise use all the pubs associated with the component_type_curies
    #
    #       **note: There are a handful cases (~5) that have multiple component_type_curies with multiple refs
    #               (when you add up all the refs associated with each component_type_curie).
    #
    #     An example is FBal0051685, csw[CS.hs.2sev]
    #
    #     This has 2 component_type_curies, each with a different reference
    #     (each reference only provides the info to add one of the component_type_curies,
    #      so I can't fix the curation to make the reference the same for both !):
    #
    #     dominant_negative_variant [FBrf0190302]
    #     missense_variant [FBrf0088202]
    #
    #     Since we're combining both component_type_curies into a single 'expresses' association in Alliance,
    #     it would be incorrect to say that both references give evidence for the single 'FBal0051685 (csw[CS.hs.2sev])
    #     expresses FBgn0000382 (csw), dominant_negative_variant, missense_variant' association.
    #
    #     I think its best we just leave the pub_curies blank for these in the linkml code and write a log message
    #     to say which FBal cassette has this issue, rather than trying to do some complex algorithm for this tiny
    #     number of cases (which would involve making two separate 'expresses' annotations
    #      - one for each component_type_curie - to be able to partition the references correctly).
    #        When we switch to using the Alliance as source of truth, curators can use the log message to know which
    #        cassettes have this problem and can fix in the Alliance by making two expresses associations.
    #
    # 2. otherwise, lookup whether the cassette allele has 'molecular_info' featureprop(s) - if it does,
    #    use all the pubs associated with all the 'molecular_info' featureprops to fill in the pub_curies
    #
    #
    # 3. otherwise, if there is a *single reference* for the cassette allele-to-parent gene relationship,
    #    use that as the pub_curies
    #
    # **Note: Its important to do this one as a last resort as its less accurate than using either 1. or 2. above,
    #         because when an allele is merged we often use an FB analysis ref instead of the ref that originally
    #         described the cassette allele, and this FB analysis ref ends up being the single reference in the
    #         cassette allele-to-parent gene relationship.
    #
    # 4. otherwise, leave pub_curies empty (there are currently only ~30 cases that end up here,
    #    because they have nothing in the 'molecular_info' free text note,
    #    so I'll try and fix that by adding the relevant info into chado).
        pubs = set()
        data_key = 'transgenic_product_class'
        if data_key in entity.prop_data.keys():
            for item in entity.prop_data[data_key]:
                # FTA-288: never cite an excluded (sequence record) pub.
                if not self.is_excluded_fbrf(item['pub']):
                    pubs.add(item['pub'])
        # FTA-232: sorted so the warning below reads the same across runs; comparing two runs' logs
        # otherwise needs the pub lists normalised before they match.
        pub_curies = ['FB:' + item for item in sorted(pubs)]
        if len(pub_curies) == 1:  # 1
            return pub_curies
        if len(pub_curies) > 1:  # 1 a
            self.log.warning(f"{entity.uniquename} has multiple comp curie with diff refs {pub_curies}")
            return []
        if 'molecular_info' in entity.props_by_type.keys():  # 2
            all_pub_ids = set()
            for prop in entity.props_by_type['molecular_info']:
                for pub_id in prop.pubs:
                    all_pub_ids.add(pub_id)
            if all_pub_ids:
                return self.lookup_pub_curies(list(all_pub_ids))
        if not pub_curies:  # try # 3
            curies = self.lookup_pub_curies(rel.pubs)  # NOTE: removes unattributed
            if len(curies) == 1:
                return curies
            if len(curies) > 1:  # 4 give error message
                self.log.warning(f"{entity.uniquename} {curies} needs fix that by adding the relevant info into chado.")
        return []

    def express_target_process(self, encoded):
        """Add the expresses and Target  associations."""
        for entity in self.fb_data_entities.values():
            rels = entity.recall_relationships(
                self.log,
                entity_role='subject',  # 'subject' or 'object'
                rel_types='alleleof',  # str or list of relationship type names
                rel_entity_types='gene'  # (features only) filter by related entity type
            )
            for rel in rels:
                if entity.uniquename not in encoded.keys():
                    component_type_curies = self.get_comp_type_curies(entity)
                    pub_curies = self.lookup_expresses_pub_curies(entity, rel)
                    if self.testing:
                        self.log.debug(f"{entity.uniquename} has parent {rel.chado_obj.object.uniquename}")
                    gene = self.feature_lookup[rel.chado_obj.object.feature_id]
                    assoc_type = self.cassette_dto_type(gene)
                    if self.testing:
                        self.log.debug(f"{entity.uniquename} {gene} has {assoc_type} association")
                    # Always a gene currently BUT might in future have
                    # subset of foreign genes so check now anyway
                    if assoc_type == 'component_free_text':
                        mess = f"cassette {entity.uniquename} has parent {gene.uniquename} "
                        mess += f"BUT assoc_type is {assoc_type} So problem"
                        self.log.error(mess)
                    elif assoc_type == 'genomic_entity_association':
                        # CassetteGenomicEntityAssociationDTO
                        if self.testing:
                            mess = f"map_cassette_associations: GenomicEntityAssociation rel:{rel} cass:"
                            mess += (f"{entity.uniquename} comp:{rel.chado_obj.object.uniquename}"
                                     f" 'expresses' {component_type_curies} ")
                            self.log.debug(mess)
                        rel_dto = agr_datatypes.CassetteGenomicEntityAssociationDTO(
                            f"FB:{entity.uniquename}",
                            f"FB:{rel.chado_obj.object.uniquename}",
                            pub_curies, False, 'expresses',
                            component_type_curies)
                        rel.linkmldto = rel_dto
                        self.cassette_genomic_entity_associations.append(rel)
                save_target = False
                pub_curies = []
                for trans in entity.prop_data['transgenic_product_class']:
                    if trans['name'] in ('RNAi_reagent', 'sgRNA', 'antisense'):
                        save_target = True
                        # FTA-288: never cite an excluded (sequence record) pub.
                        if not self.is_excluded_fbrf(trans['pub']):
                            pub_curies.append(f"FB:{trans['pub']}")
                if save_target:
                    # Because the relationship is used for both expresses and targets
                    # we want to copy that and not overwrite it.
                    new_rel = copy.copy(rel)  # Create independent copy
                    # CassetteGenomicEntityAssociationDTO
                    if self.testing:
                        mess = "map_cassette_associations: GenomicEntityAssociation "
                        mess += f"rel:{new_rel} cass:{entity.uniquename} comp:{new_rel.chado_obj.object.uniquename} 'targets'"
                        self.log.debug(mess)
                    rel_dto = agr_datatypes.CassetteGenomicEntityAssociationDTO(
                        f"FB:{entity.uniquename}",
                        f"FB:{new_rel.chado_obj.object.uniquename}",
                        pub_curies, False, 'targets')
                    new_rel.linkmldto = rel_dto
                    self.cassette_genomic_entity_associations.append(new_rel)

    def map_cassette_associations(self):
        """Map transgenic cassette-component associations to Alliance object."""
        self.log.info('Map cassette-component associations to Alliance object.')
        CASSETTE = 0
        COMPONENT = 1
        counter = 0

        map_relationship = {'has_reg_region': 'is_regulated_by',
                            'tagged_with': 'tagged_with',
                            'carries_tool': 'contains',
                            'encodes_tool': 'expresses'}
        bad_relationship_count = {}
        encoded = {}  # dict to store if cassette assoc mapped by encodes_tool
        # go through cassettes and make the cassette-component associations.
        for cassette_cassette_key, cassette_cassette_rels in self.cassette_cassette_rels.items():
            cassette_feature_id = cassette_cassette_key[CASSETTE]
            cassette = self.fb_data_entities[cassette_feature_id]
            cassette_curie = f'FB:{cassette.uniquename}'
            component = self.feature_lookup[cassette_cassette_key[COMPONENT]]
            component_curie = f'FB:{component["uniquename"]}'
            assoc_type = self.cassette_dto_type(component)
            # first_feat_rel = cassette_cassette_rels[0]
            all_pub_ids = []
            for cassette_cassette_rel in cassette_cassette_rels:
                all_pub_ids.extend(cassette_cassette_rel.pubs)
            # first_feat_rel.pubs = all_pub_ids
            pub_curies = self.lookup_pub_curies(all_pub_ids)

            for cassette_rel in cassette_cassette_rels:
                # rel_type_name = cassette_cassette_rels[0].chado_obj.type.name
                rel_type_name = cassette_rel.chado_obj.type.name
                if rel_type_name in map_relationship:
                    rel_type_name = map_relationship[rel_type_name]
                else:
                    if rel_type_name not in bad_relationship_count:
                        bad_relationship_count[rel_type_name] = 0
                    else:
                        bad_relationship_count[rel_type_name] += 1
                    continue
                component_type_curies = []
                if rel_type_name == 'expresses':
                    encoded[cassette.uniquename] = 1
                    component_type_curies = self.get_comp_type_curies(cassette)
                if assoc_type == 'component_free_text':
                    # CassetteComponentSlotAnnotationDTO
                    if self.testing:
                        mess = "map_cassette_associations: ComponentSlotAnnotation cass:"
                        mess += f"{cassette_curie} comp:{component_curie} '{rel_type_name}'"
                        self.log.debug(mess)
                    symbol = component['symbol']
                    organism_id = component['organism_id']
                    taxon_text = self.organism_lookup[organism_id]['full_species_name']
                    taxon_curie = self.organism_lookup[organism_id]['taxon_curie']
                    rel_dto = agr_datatypes.CassetteComponentSlotAnnotationDTO(
                        rel_type_name, symbol, taxon_curie,
                        taxon_text, pub_curies).dict_export()
                    cassette.linkmldto.cassette_component_dtos.append(rel_dto)
                elif assoc_type == 'tool_association':
                    # CassetteTransgenicToolAssociationDTO
                    if self.testing:
                        mess = "map_cassette_associations: TransgenicToolAssociation cass:"
                        mess += f"{cassette_curie} comp:{component_curie} '{rel_type_name}'"
                        self.log.debug(mess)
                    rel_dto = agr_datatypes.CassetteTransgenicToolAssociationDTO(
                        cassette_curie, component_curie,
                        pub_curies, False, rel_type_name)
                    # first_feat_rel.linkmldto = rel_dto
                    cassette_rel.linkmldto = rel_dto
                    self.cassette_tool_associations.append(cassette_rel)
                elif assoc_type == 'genomic_entity_association':
                    # CassetteGenomicEntityAssociationDTO
                    if self.testing:
                        mess = "map_cassette_associations: GenomicEntityAssociation cass:"
                        mess += f"{cassette_curie} comp:{component_curie} '{rel_type_name}'"
                        mess += f"{'|'.join(component_type_curies)}"
                        self.log.debug(mess)
                    rel_dto = agr_datatypes.CassetteGenomicEntityAssociationDTO(
                        cassette_curie, component_curie,
                        pub_curies, False, rel_type_name,
                        component_type_curies)
                    # first_feat_rel.linkmldto = rel_dto
                    cassette_rel.linkmldto = rel_dto
                    self.cassette_genomic_entity_associations.append(cassette_rel)
                elif assoc_type == 'str_association':
                    # CassetteStrAssociationDTO (FTA-228).
                    if self.testing:
                        mess = "map_cassette_associations: StrAssociation cass:"
                        mess += f"{cassette_curie} comp:{component_curie} '{rel_type_name}'"
                        self.log.debug(mess)
                    rel_dto = agr_datatypes.CassetteStrAssociationDTO(
                        cassette_curie, component_curie,
                        pub_curies, False, rel_type_name)
                    cassette_rel.linkmldto = rel_dto
                    self.cassette_str_associations.append(cassette_rel)
            if cassette.is_obsolete is True or component['is_obsolete'] is True:
                self.log.error(f"{cassette_curie} {component_curie} should never be obsolete??")
            counter += 1
        for key, count in bad_relationship_count.items():
            self.log.error(f'Bad relationship count for {key}: {count}')
        self.log.info(f'Generated {counter} cassette-component unique associations.')

        self.express_target_process(encoded)

        return

    def synthesize_cassette_associations(self):
        """Get cassette-to-component relationships."""
        self.log.info('Synthesize cassette-to-component relationships.')
        cassette_counter = 0
        component_counter = 0
        for cassette in self.fb_data_entities.values():
            relevant_cassette_rels = cassette.recall_relationships(
                self.log, entity_role='subject',
                rel_types=['has_reg_region', 'tagged_with', 'carries_tool', 'encodes_tool'])
            if relevant_cassette_rels:
                cassette_counter += 1
            # put the data into cassette_cassette_key with the cassette (FBal) first and the component second
            # cassette_rel.chado_obj.subject_id is the feature_of the cassette (chado subject_id)
            # cassette_rel.chado_obj.object_id is the feature_id of the component (chado object_id)
            for cassette_rel in relevant_cassette_rels:
                try:
                    cassette_cassette_key = (cassette_rel.chado_obj.subject_id, cassette_rel.chado_obj.object_id)
                except AttributeError:
                    self.log.error(f"problem {cassette} {cassette_rel}")
                    raise
                try:
                    self.cassette_cassette_rels[cassette_cassette_key].append(cassette_rel)
                except KeyError:
                    self.cassette_cassette_rels[cassette_cassette_key] = [cassette_rel]
                    component_counter += 1
        self.log.info(f'Found {component_counter} components for {cassette_counter} cassettes.')

    # Anonymous cassette methods (data passed in from ConstructHandler).
    def receive_anon_cassette_data(self, anon_data):
        """Receive extracted anonymous cassette data from ConstructHandler.

        Args:
            anon_data: list of dicts, each with keys:
                'construct_uniquename', 'direct_rels', 'tool_uses_data'
        """
        self.log.info(f'Received anonymous cassette data for {len(anon_data)} constructs.')
        self.anon_cassette_data = anon_data

    def map_anon_cassette_basic(self):
        """Create basic anonymous CassetteDTOs for constructs with direct tool data."""
        self.log.info('Map anonymous cassette basic info.')
        counter = 0
        for data in self.anon_cassette_data:
            construct_uniquename = data['construct_uniquename']
            cassette_id = f'FB:{construct_uniquename}_cas'
            agr_cassette = agr_datatypes.CassetteDTO()
            agr_cassette.placeholder = True
            agr_cassette.primary_external_id = cassette_id
            agr_cassette.obsolete = False
            agr_cassette.cassette_symbol_dto = agr_datatypes.NameSlotAnnotationDTO(
                'nomenclature_symbol', cassette_id, cassette_id, []).dict_export()
            dp_xref = agr_datatypes.CrossReferenceDTO(
                'FB', f'FB:{construct_uniquename}', 'construct', cassette_id).dict_export()
            agr_cassette.data_provider_dto = agr_datatypes.DataProviderDTO(
                dp_xref).dict_export()
            fb_entity = fb_datatypes.FBExportEntity()
            fb_entity.linkmldto = agr_cassette
            self.anon_cassettes.append(fb_entity)
            data['anon_cassette_dto'] = agr_cassette
            counter += 1
        self.log.info(f'Created {counter} anonymous CassetteDTOs.')

    def map_anon_cassette_simple_components(self):
        """Map simple component relationships to anonymous cassette associations."""
        self.log.info('Map anonymous cassette simple components.')
        rel_type_mapping = {
            'has_reg_region': 'is_regulated_by',
            'tagged_with': 'tagged_with',
            'carries_tool': 'contains',
        }
        counter = 0
        for data in self.anon_cassette_data:
            # FTA-182: generic TI entries use the gated path below.
            if data.get('is_generic_ti'):
                continue
            cassette_id = f'FB:{data["construct_uniquename"]}_cas'
            for rel in data['direct_rels']:
                if rel['rel_type'] not in rel_type_mapping:
                    continue
                alliance_rel = rel_type_mapping[rel['rel_type']]
                component = self.feature_lookup[rel['object_feature_id']]
                component_curie = component['curie']
                pub_curies = self.lookup_pub_curies(rel['pub_ids'])
                if component['uniquename'].startswith('FBto'):
                    fb_rel = fb_datatypes.FBExportEntity()
                    rel_dto = agr_datatypes.CassetteTransgenicToolAssociationDTO(
                        cassette_id, component_curie, pub_curies, False, alliance_rel)
                    fb_rel.linkmldto = rel_dto
                    self.anon_cassette_tool_associations.append(fb_rel)
                elif component['uniquename'].startswith('FBgn'):
                    fb_rel = fb_datatypes.FBExportEntity()
                    rel_dto = agr_datatypes.CassetteGenomicEntityAssociationDTO(
                        cassette_id, component_curie, pub_curies, False, alliance_rel)
                    fb_rel.linkmldto = rel_dto
                    self.anon_cassette_genomic_entity_associations.append(fb_rel)
                elif component['uniquename'].startswith('FBsf'):
                    # FTA-229: STR FBsf become a CassetteStrAssociationDTO. In fb_2026_02 no STR
                    # FBsf reaches this method (every cassette-STR link is "encodes_tool", handled
                    # in map_anon_cassette_encodes_tool), so this branch is defensive: it keeps the
                    # two paths consistent if such a relationship is ever curated.
                    if self._is_str_seqfeat(component) and self._export_str_assocs():
                        fb_rel = fb_datatypes.FBExportEntity()
                        fb_rel.linkmldto = agr_datatypes.CassetteStrAssociationDTO(
                            cassette_id, component_curie, pub_curies, False, alliance_rel)
                        self.anon_cassette_str_associations.append(fb_rel)
                    else:
                        symbol = component['symbol']
                        organism_id = component['organism_id']
                        taxon_text = self.organism_lookup[organism_id]['full_species_name']
                        taxon_curie = self.organism_lookup[organism_id]['taxon_curie']
                        comp_dto = agr_datatypes.CassetteComponentSlotAnnotationDTO(
                            alliance_rel, symbol, taxon_curie, taxon_text,
                            pub_curies).dict_export()
                        data['anon_cassette_dto'].cassette_component_dtos.append(comp_dto)
                counter += 1
        self.log.info(f'Mapped {counter} simple component associations for anonymous cassettes.')

    def map_anon_cassette_encodes_tool(self):
        """Map encodes_tool relationships to anonymous cassette associations."""
        self.log.info('Map anonymous cassette encodes_tool relationships.')
        counter = 0
        for data in self.anon_cassette_data:
            # FTA-182: generic TI entries use the gated path below.
            if data.get('is_generic_ti'):
                continue
            cassette_id = f'FB:{data["construct_uniquename"]}_cas'
            for rel in data['direct_rels']:
                if rel['rel_type'] != 'encodes_tool':
                    continue
                component = self.feature_lookup[rel['object_feature_id']]
                component_curie = component['curie']
                pub_curies = self.lookup_pub_curies(rel['pub_ids'])
                if component['uniquename'].startswith('FBto'):
                    fb_rel = fb_datatypes.FBExportEntity()
                    rel_dto = agr_datatypes.CassetteTransgenicToolAssociationDTO(
                        cassette_id, component_curie, pub_curies, False, 'expresses')
                    fb_rel.linkmldto = rel_dto
                    self.anon_cassette_tool_associations.append(fb_rel)
                elif component['uniquename'].startswith('FBgn'):
                    fb_rel = fb_datatypes.FBExportEntity()
                    rel_dto = agr_datatypes.CassetteGenomicEntityAssociationDTO(
                        cassette_id, component_curie, pub_curies, False, 'expresses')
                    fb_rel.linkmldto = rel_dto
                    self.anon_cassette_genomic_entity_associations.append(fb_rel)
                elif component['uniquename'].startswith('FBsf'):
                    # FTA-229: STR FBsf are submitted as SequenceTargetingReagents, so their
                    # cassette components become a CassetteStrAssociationDTO; non-STR FBsf keep
                    # the inline free-text component slot annotation for now.
                    if self._is_str_seqfeat(component) and self._export_str_assocs():
                        fb_rel = fb_datatypes.FBExportEntity()
                        fb_rel.linkmldto = agr_datatypes.CassetteStrAssociationDTO(
                            cassette_id, component_curie, pub_curies, False, 'expresses')
                        self.anon_cassette_str_associations.append(fb_rel)
                    else:
                        symbol = component['symbol']
                        organism_id = component['organism_id']
                        taxon_text = self.organism_lookup[organism_id]['full_species_name']
                        taxon_curie = self.organism_lookup[organism_id]['taxon_curie']
                        comp_dto = agr_datatypes.CassetteComponentSlotAnnotationDTO(
                            'expresses', symbol, taxon_curie, taxon_text,
                            pub_curies).dict_export()
                        data['anon_cassette_dto'].cassette_component_dtos.append(comp_dto)
                counter += 1
        self.log.info(f'Mapped {counter} encodes_tool associations for anonymous cassettes.')

    def map_anon_cassette_tool_uses(self):
        """Map tool_uses data to anonymous cassette use DTOs.

        Create one CassetteUseSlotAnnotationDTO per FBcv term, with only
        the pubs that give evidence for that specific term.
        """
        self.log.info('Map anonymous cassette tool_uses.')
        counter = 0
        for data in self.anon_cassette_data:
            # FTA-182: generic TI entries use the gated path below.
            if data.get('is_generic_ti'):
                continue
            if not data['tool_uses_data']:
                continue
            # Group pub_ids by FBcv accession.
            accession_to_pub_ids = {}
            for entry in data['tool_uses_data']:
                accession = entry['accession']
                if accession not in accession_to_pub_ids:
                    accession_to_pub_ids[accession] = []
                accession_to_pub_ids[accession].append(entry['pub_id'])
            # Create one DTO per FBcv term.
            for accession, pub_ids in accession_to_pub_ids.items():
                pub_curies = self.lookup_pub_curies(pub_ids)
                use_curies = [f'FBcv:{accession}']
                slot_dto = agr_datatypes.CassetteUseSlotAnnotationDTO(
                    pub_curies, use_curies).dict_export()
                data['anon_cassette_dto'].cassette_use_dtos.append(slot_dto)
                counter += 1
        self.log.info(f'Mapped {counter} tool_uses DTOs for anonymous cassettes.')

    # FTA-182: alliance-side relation names for each chado tool rel_type.
    _tool_rel_alliance_name = {
        'has_reg_region': 'is_regulated_by',
        'tagged_with': 'tagged_with',
        'carries_tool': 'contains',
        'encodes_tool': 'expresses',
    }

    def _append_cassette_tool_dto(self, cassette_id, rel_type, object_feature_id,
                                  pub_curies, cassette_dto):
        """Dispatch a tool direct_rel to the right cassette DTO list.

        Shared by the FTA-182 generic-TI path. Mirrors the FBto/FBgn/FBsf
        branching in map_anon_cassette_simple_components /
        map_anon_cassette_encodes_tool so behavior stays consistent.
        """
        alliance_rel = self._tool_rel_alliance_name.get(rel_type)
        if alliance_rel is None:
            return False
        component = self.feature_lookup[object_feature_id]
        component_curie = component['curie']
        uname = component['uniquename']
        if uname.startswith('FBto'):
            fb_rel = fb_datatypes.FBExportEntity()
            fb_rel.linkmldto = agr_datatypes.CassetteTransgenicToolAssociationDTO(
                cassette_id, component_curie, pub_curies, False, alliance_rel)
            self.anon_cassette_tool_associations.append(fb_rel)
            return True
        if uname.startswith('FBgn'):
            fb_rel = fb_datatypes.FBExportEntity()
            fb_rel.linkmldto = agr_datatypes.CassetteGenomicEntityAssociationDTO(
                cassette_id, component_curie, pub_curies, False, alliance_rel)
            self.anon_cassette_genomic_entity_associations.append(fb_rel)
            return True
        if uname.startswith('FBsf'):
            # FTA-231: STR FBsf become a CassetteStrAssociationDTO; non-STR FBsf keep the
            # inline free-text component slot annotation for now.
            if self._is_str_seqfeat(component) and self._export_str_assocs():
                fb_rel = fb_datatypes.FBExportEntity()
                fb_rel.linkmldto = agr_datatypes.CassetteStrAssociationDTO(
                    cassette_id, component_curie, pub_curies, False, alliance_rel)
                self.anon_cassette_str_associations.append(fb_rel)
                return True
            organism_id = component['organism_id']
            comp_dto = agr_datatypes.CassetteComponentSlotAnnotationDTO(
                alliance_rel, component['symbol'],
                self.organism_lookup[organism_id]['taxon_curie'],
                self.organism_lookup[organism_id]['full_species_name'],
                pub_curies).dict_export()
            cassette_dto.cassette_component_dtos.append(comp_dto)
            return True
        return False

    def map_anon_generic_ti_tool_data(self):
        """Emit tool data for generic-TI anon cassettes per FTA-182 gating.

        For each <FBti>_cas entry flagged is_generic_ti:
          * Parent FBtp tool data (direct_rels + tool_uses) is emitted with
            BLANK pub_curies, only if propagate_transgenic_uses is True.
          * Per associated FBal: if is_represented_at_alliance_as passes,
            emit FBal tool data with the FBal's own pub_curies; else attach
            an internal_note NoteDTO and increment a warning counter.
        Deduplicates across sources keyed by (cassette_id, rel_type,
        object_feature_id); pub_curies are unioned when the same tool comes
        from multiple FBals (or parent + FBal).
        """
        self.log.info('Map anonymous cassette tool data for generic TI insertions (FTA-182).')
        rel_counter = 0
        tu_counter = 0
        ir_failures = 0
        for data in self.anon_cassette_data:
            if not data.get('is_generic_ti'):
                continue
            cassette_id = f'FB:{data["construct_uniquename"]}_cas'
            cassette_dto = data['anon_cassette_dto']
            propagate = data.get('propagate_transgenic_uses', True)
            # Accumulate across sources for dedup.
            rels_by_key = {}      # (rel_type, object_feature_id) -> set(pub_curies)
            tool_uses_by_acc = {}  # accession -> set(pub_curies)
            # 1. Parent FBtp data, only if propagate.
            # FTA-182 v3: if the producedby FR has exactly ONE pub, use it as
            # the pub_curie for parent-sourced tool data; otherwise blank.
            if propagate:
                producedby_pubs = data.get('producedby_pub_ids', [])
                if len(producedby_pubs) == 1:
                    parent_pub_curies = self.lookup_pub_curies(producedby_pubs)
                else:
                    parent_pub_curies = []
                for rel in data.get('direct_rels', []):
                    if rel['rel_type'] not in self._tool_rel_alliance_name:
                        continue
                    key = (rel['rel_type'], rel['object_feature_id'])
                    rels_by_key.setdefault(key, set()).update(parent_pub_curies)
                for tu in data.get('tool_uses_data', []):
                    tool_uses_by_acc.setdefault(tu['accession'], set()).update(parent_pub_curies)
            # 2. Per associated FBal.
            for fbal in data.get('associated_alleles', []):
                has_tool = bool(fbal['direct_rels']) or bool(fbal['tool_uses_data'])
                if not has_tool:
                    continue
                if fbal['is_represented_at_alliance_as']:
                    for rel in fbal['direct_rels']:
                        if rel['rel_type'] not in self._tool_rel_alliance_name:
                            continue
                        key = (rel['rel_type'], rel['object_feature_id'])
                        pub_curies = self.lookup_pub_curies(rel['pub_ids'])
                        rels_by_key.setdefault(key, set()).update(pub_curies)
                    for tu in fbal['tool_uses_data']:
                        pub_curies = self.lookup_pub_curies([tu['pub_id']])
                        tool_uses_by_acc.setdefault(tu['accession'], set()).update(pub_curies)
                else:
                    self.log.warning(
                        f"Skipping tool data from {fbal['uniquename']} for "
                        f"{cassette_id}: failed 'is_represented_at_alliance_as' "
                        f"cross-check.")
                    note_dto = agr_datatypes.NoteDTO(
                        'internal_note',
                        f"FTA: unable to add tool information from "
                        f"{fbal['uniquename']} (failed "
                        f"'is_represented_at_alliance_as' cross-check)",
                        []).dict_export()
                    cassette_dto.note_dtos.append(note_dto)
                    ir_failures += 1
            # 3. Emit deduped DTOs.
            for (rel_type, obj_fid), pub_set in rels_by_key.items():
                emitted = self._append_cassette_tool_dto(
                    cassette_id, rel_type, obj_fid,
                    sorted(pub_set), cassette_dto)
                if emitted:
                    rel_counter += 1
            for accession, pub_set in tool_uses_by_acc.items():
                slot_dto = agr_datatypes.CassetteUseSlotAnnotationDTO(
                    sorted(pub_set), [f'FBcv:{accession}']).dict_export()
                cassette_dto.cassette_use_dtos.append(slot_dto)
                tu_counter += 1
        self.log.info(
            f'Generic TI anon cassettes: {rel_counter} tool component DTOs, '
            f'{tu_counter} tool_uses DTOs, '
            f"{ir_failures} 'is_represented_at_alliance_as' cross-check failures.")

    def map_anon_cassettes(self):
        """Orchestrate anonymous cassette mapping from ConstructHandler data."""
        self.log.info('Map anonymous cassettes from construct data.')
        if not self.anon_cassette_data:
            self.log.info('No anonymous cassette data to map.')
            return
        self.map_anon_cassette_basic()
        self.map_anon_cassette_simple_components()
        self.map_anon_cassette_encodes_tool()
        self.map_anon_cassette_tool_uses()
        # FTA-182: gated tool data for generic-TI anon cassettes.
        self.map_anon_generic_ti_tool_data()

    def export_anon_cassettes(self):
        """Flag and export anonymous cassette data, appending to existing export dicts."""
        self.log.info('Export anonymous cassette data.')
        if not self.anon_cassette_data:
            self.log.info('No anonymous cassette data to export.')
            return
        self.flag_internal_fb_entities('anon_cassettes')
        self.flag_unexportable_entities(self.anon_cassettes, 'cassette_ingest_set')
        self.flag_internal_fb_entities('anon_cassette_tool_associations')
        self.flag_unexportable_entities(
            self.anon_cassette_tool_associations,
            'cassette_transgenic_tool_association_ingest_set')
        self.flag_internal_fb_entities('anon_cassette_genomic_entity_associations')
        self.flag_unexportable_entities(
            self.anon_cassette_genomic_entity_associations,
            'cassette_genomic_entity_association_ingest_set')
        self.flag_internal_fb_entities('anon_cassette_str_associations')
        self.flag_unexportable_entities(
            self.anon_cassette_str_associations,
            'cassette_str_association_ingest_set')
        # Append exportable anon cassettes to the existing export dicts.
        anon_count = 0
        for entity in self.anon_cassettes:
            if entity.for_export is True:
                self.export_data['cassette_ingest_set'].append(
                    entity.linkmldto.dict_export())
                anon_count += 1
        self.log.info(f'Appended {anon_count} anonymous cassettes to cassette_ingest_set.')
        tool_count = 0
        for entity in self.anon_cassette_tool_associations:
            if entity.for_export is True:
                self.export_data['cassette_transgenic_tool_association_ingest_set'].append(
                    entity.linkmldto.dict_export())
                tool_count += 1
        self.log.info(f'Appended {tool_count} anon cassette tool associations.')
        ge_count = 0
        for entity in self.anon_cassette_genomic_entity_associations:
            if entity.for_export is True:
                self.export_data['cassette_genomic_entity_association_ingest_set'].append(
                    entity.linkmldto.dict_export())
                ge_count += 1
        self.log.info(f'Appended {ge_count} anon cassette genomic entity associations.')
        str_count = 0
        for entity in self.anon_cassette_str_associations:
            if entity.for_export is True:
                self.export_data['cassette_str_association_ingest_set'].append(
                    entity.linkmldto.dict_export())
                str_count += 1
        self.log.info(f'Appended {str_count} anon cassette STR associations.')

    def populate_anon_cassettes_from_constructs(self, session):
        """Run ConstructHandler, ingest anon-cassette data, map both batches, and export.

        Encapsulates the full ADD_CASS_TO_CONSTRUCT=YES pipeline that previously
        lived in the export script's main(): builds an anon cassette set from
        the FTA-181 non-generic batch, then layers the FTA-136 generic-TI batch
        on top, and emits both via a single export pass to avoid duplicating
        the FTA-181 entries.
        """
        # Lazy import: keeps construct_handler off the import graph for callers
        # that don't need anon cassettes, and avoids any future circular-import risk.
        from construct_handler import ConstructHandler
        from utils import export_chado_data

        self.log.info('Running ConstructHandler to get anonymous cassette data.')
        cons_handler = ConstructHandler(self.log, self.testing)
        export_chado_data(session, self.log, cons_handler)

        anon_data = cons_handler.get_anon_cassette_data()
        self.receive_anon_cassette_data(anon_data)
        self.map_anon_cassettes()
        # Note: do NOT export yet. self.anon_cassettes accumulates across
        # both map passes below, and export_anon_cassettes iterates the
        # full list, so calling it twice would duplicate the FTA-181
        # batch in cassette_ingest_set. Single export at the end covers
        # both batches.
        # FTA-136: Anonymous constructs are already created by ConstructHandler.
        # Pass their data to CassetteHandler for anonymous cassette creation.
        generic_ti_data = cons_handler.get_generic_ti_anon_construct_data()
        if generic_ti_data:
            cassette_data = cons_handler.generic_ti_data_for_cassette_handler(generic_ti_data)
            self.receive_anon_cassette_data(cassette_data)
            self.map_anon_cassettes()
            self.log.info(
                f'Created {len(generic_ti_data)} anonymous constructs '
                f'and cassettes for generic TI insertions.'
            )
        else:
            self.log.info('No generic TI insertions found.')
        # Export both batches (FTA-181 non-generic + FTA-136 generic TI) together.
        self.export_anon_cassettes()

    # Elaborate on synthesize_info() for the Handler.
    def synthesize_info(self):
        """Extend the method for the CassetteHandler."""
        super().synthesize_info()
        self.synthesize_synonyms()
        self.synthesize_secondary_ids()
        self.synthesize_cassette_associations()

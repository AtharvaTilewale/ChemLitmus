"""ChemLitmus: High-performance SMILES validation and PubChem lookup."""

from pathlib import Path
from typing import Optional, Union, List, Callable, Dict
import concurrent.futures

from chemlitmus.config import settings
from chemlitmus.core.database import DatabaseManager
from chemlitmus.core.pubchem import LookupResult, PubChemClient, PubChemCompound
from chemlitmus.core.smiles import SMILESValidationResult, validate_smiles, generate_structure
from chemlitmus.core.standardize import (
    StandardizeResult,
    StepResult,
    standardize_smiles,
    VALID_STEPS as STANDARDIZE_STEPS,
)
from chemlitmus.core.tautomers import (
    TautomerResult,
    enumerate_tautomers,
)
from chemlitmus.core.rgroup import rgroup_decomposition, RGroupResult
from chemlitmus.core.augment import augment_smiles, AugmentResult
from chemlitmus.core.atommap import map_atoms, AtomMapResult
from chemlitmus.core.reaction import validate_reaction, ReactionResult
from chemlitmus.core.conformers import generate_conformers, ConformerResult
from chemlitmus.core.scaffold import extract_scaffold, ScaffoldResult
from chemlitmus.core.stereo import analyze_stereochemistry, StereoResult
from chemlitmus.core.iupacname import (
    IUPACResult,
    get_iupac_name,
)
from chemlitmus.core.cheminfo import (
    FingerprintResult,
    FilterResult,
    SimilarityResult,
    SubstructureHit,
    compute_fingerprint,
    apply_filters,
    compute_similarity,
    substructure_search,
)
from chemlitmus.core.identity import (
    IDENTITY_LEVELS,
    IdentityKeys,
    IdentityGroup,
    IdentityReport,
    compute_identity,
    group_by_identity,
    strictest_shared_level,
    describe_difference,
)
from chemlitmus.core.libdiff import DiffEntry, LibraryDiff, diff_libraries
from chemlitmus.core.diagnose import (
    DIAGNOSTIC_CATEGORIES,
    SmilesProblem,
    SmilesDiagnosis,
    diagnose_smiles,
)
from chemlitmus.core.smartsaudit import (
    SmartsAuditResult,
    PatternAudit,
    SensitivitySummary,
    SmartsExplanation,
    AtomExplanation,
    PREPARATIONS,
    AUDIT_CHECKS,
    audit_smarts,
    explain_smarts,
    load_patterns,
    load_reference_library,
    prepare_molecule,
)
from chemlitmus.core.dataset_audit import DatasetAudit, ISSUE_CATALOGUE, audit_dataset
from chemlitmus.core.splits import SplitReport, make_splits
from chemlitmus.core.generation import GenerationReport, evaluate_generated
from chemlitmus.core.leakage import LeakageReport, leakage_report
from chemlitmus.core.labels import LabelConflictReport, label_conflicts
from chemlitmus.core.cliffs import CliffReport, activity_cliffs
from chemlitmus.core.report import CleanPolicy, GatePolicy, GateResult, evaluate_gates, render_html, write_audit_outputs
from chemlitmus.core.cleanup import CleanupProposal, CleanupReport, propose_cleanup
from chemlitmus.core.records import Issue, Record, RecordSet, SchemaError, read_records
from chemlitmus.core.policy import ChemicalPolicy, RepairPolicy, SeverityPolicy, resolve_policy
from chemlitmus.core.manifest import RunManifest, new_manifest
from chemlitmus.core.smiles import SmilesParseError, mol_from_smiles, split_smiles_field
from chemlitmus.core.smartsproof import CatalogueProof, PatternProof, ProofResult, SatisfiabilityResult, equivalent, prove_catalogue, satisfiable, subsumes
from chemlitmus.core.smartsdiff import PatternDiff, RDKIT_CATALOGS, SmartsDiffResult, diff_smarts
from chemlitmus.providers import (
    PROVIDERS,
    DEFAULT_SOURCES,
    CompoundRecord,
    ResolveResult,
    SourceOutcome,
    Correction,
    PairDifference,
    ConcordanceRow,
    ConcordanceReport,
    concordance,
    ProviderError,
    get_provider,
    resolve,
    unichem_xrefs,
)
from chemlitmus.utils.parsers import parse_compounds_file
from chemlitmus.utils.export import export_results

__version__ = "1.0.0"
__author__ = "Atharva Tilewale"
__license__ = "MIT"


def lookup_detailed(
    query: Union[str, int],
    search_type: str = "auto",
    use_cache: bool = True,
) -> LookupResult:
    """Look a compound up in PubChem and say what happened.

    Names PubChem does not know are retried with cleaned-up spellings and then parsed with OPSIN.
    The result's ``status`` separates "not found" from a network error, and ``reason`` explains it.
    """
    query_str = str(query).strip()
    db = DatabaseManager()

    if use_cache:
        db.init_db()
        cached = db.get_cached_compound(query_str)
        if cached:
            return LookupResult(query=query_str, status="found", compound=cached)

    result = PubChemClient().resolve(query_str, search_type=search_type)
    compound = result.compound

    # A structure PubChem does not hold yet is not cached: it may be added later
    if compound and compound.cid and use_cache:
        db.cache_compound(query_str, compound)
        # How this query was matched says nothing about a later lookup by SMILES or CID
        plain = compound.model_copy(update={"matched_name": None, "match_method": None})
        if compound.canonical_smiles:
            db.cache_compound(compound.canonical_smiles, plain)
        db.cache_compound(str(compound.cid), plain)

    return result


def lookup(
    query: Union[str, int],
    search_type: str = "auto",
    use_cache: bool = True,
) -> Optional[PubChemCompound]:
    """Lookup chemical compound information from PubChem with local caching.

    Returns None on any failure; use :func:`lookup_detailed` for the reason.
    """
    return lookup_detailed(query, search_type=search_type, use_cache=use_cache).compound


def lookup_by_name(name: str, use_cache: bool = True) -> Optional[PubChemCompound]:
    """
    Search PubChem for a chemical by its common or IUPAC name.
    
    Args:
        name: The chemical name (e.g., "Aspirin", "benzene")
        use_cache: Whether to use the local SQLite database
        
    Returns:
        PubChemCompound object or None if not found
    """
    return lookup(name, search_type="name", use_cache=use_cache)

def lookup_file(
    input_file: Union[str, Path],
    output_file: Optional[Union[str, Path]] = None,
    output_format: str = "csv",
    remove_duplicates: bool = True,
    progress_callback: Optional[Callable] = None,
) -> List[PubChemCompound]:
    """Process a batch file of SMILES/CIDs using multithreading."""
    input_path = Path(input_file)
    queries = parse_compounds_file(input_path)
    
    if remove_duplicates:
        queries = list(dict.fromkeys(queries))
        
    results = []
    
    with concurrent.futures.ThreadPoolExecutor(max_workers=settings.max_workers) as executor:
        # Submit all tasks to the thread pool
        future_to_query = {executor.submit(lookup, query): query for query in queries}
        
        for future in concurrent.futures.as_completed(future_to_query):
            query = future_to_query[future]
            try:
                compound = future.result()
                if compound:
                    results.append(compound)
                else:
                    results.append(PubChemCompound(input_query=query))
            except Exception:
                results.append(PubChemCompound(input_query=query))
            
            if progress_callback:
                progress_callback()

    if output_file:
        export_results(results, Path(output_file), output_format)
        
    return results


def download_structure(
    cid: int,
    format: str = "sdf",
    dimension: str = "3d",
    output_dir: str = "structures",
    force: bool = False,
) -> str:
    """Download a single chemical structure from PubChem."""
    client = PubChemClient()
    return client.download_structure(cid, format, dimension, output_dir, force)

__all__ = [
    # Dataset audit, leakage, labels, reports
    "audit_dataset",
    "DatasetAudit",
    "ISSUE_CATALOGUE",
    "leakage_report",
    "LeakageReport",
    "label_conflicts",
    "activity_cliffs",
    "CliffReport",
    "LabelConflictReport",
    "GatePolicy",
    "GateResult",
    "CleanPolicy",
    "evaluate_gates",
    "write_audit_outputs",
    "render_html",
    # Splits and generation
    "make_splits",
    "SplitReport",
    "evaluate_generated",
    "GenerationReport",
    # Catalogue cleanup proposals
    "propose_cleanup",
    "CleanupReport",
    "CleanupProposal",
    # Records, policy, provenance
    "Record",
    "RecordSet",
    "Issue",
    "SchemaError",
    "read_records",
    "ChemicalPolicy",
    "RepairPolicy",
    "SeverityPolicy",
    "resolve_policy",
    "RunManifest",
    "new_manifest",
    "SmilesParseError",
    "mol_from_smiles",
    "split_smiles_field",
    # SMARTS containment proofs
    "subsumes",
    "equivalent",
    "satisfiable",
    "prove_catalogue",
    "ProofResult",
    "SatisfiabilityResult",
    "PatternProof",
    "CatalogueProof",
    # SMARTS catalogue diff
    "diff_smarts",
    "SmartsDiffResult",
    "PatternDiff",
    "RDKIT_CATALOGS",
    # Multi-database lookup
    "PROVIDERS",
    "DEFAULT_SOURCES",
    "CompoundRecord",
    "ResolveResult",
    "SourceOutcome",
    "Correction",
    "PairDifference",
    "ConcordanceRow",
    "ConcordanceReport",
    "concordance",
    "ProviderError",
    "get_provider",
    "resolve",
    "unichem_xrefs",
    # Molecular identity and library comparison
    "IDENTITY_LEVELS",
    "IdentityKeys",
    "IdentityGroup",
    "IdentityReport",
    "compute_identity",
    "group_by_identity",
    "strictest_shared_level",
    "describe_difference",
    "DiffEntry",
    "LibraryDiff",
    "diff_libraries",
    # SMILES diagnostics
    "DIAGNOSTIC_CATEGORIES",
    "SmilesProblem",
    "SmilesDiagnosis",
    "diagnose_smiles",
    # SMARTS auditing
    "SmartsAuditResult",
    "PatternAudit",
    "SensitivitySummary",
    "SmartsExplanation",
    "AtomExplanation",
    "PREPARATIONS",
    "AUDIT_CHECKS",
    "audit_smarts",
    "explain_smarts",
    "load_patterns",
    "load_reference_library",
    "prepare_molecule",
    "lookup",
    "lookup_by_name",
    "lookup_file",
    "download_structure",
    "generate_structure",
    "validate_smiles",
    "compute_fingerprint",
    "apply_filters",
    "compute_similarity",
    "substructure_search",
    "SubstructureHit",
    "standardize_smiles",
    "StandardizeResult",
    "STANDARDIZE_STEPS",
    "get_iupac_name",
    "IUPACResult",
    "enumerate_tautomers",
    "TautomerResult",
    "rgroup_decomposition",
    "RGroupResult",
    "augment_smiles",
    "AugmentResult",
    "map_atoms",
    "AtomMapResult",
    "validate_reaction",
    "ReactionResult",
    "generate_conformers",
    "ConformerResult",
    "extract_scaffold",
    "ScaffoldResult",
    "analyze_stereochemistry",
    "StereoResult",
    "SMILESValidationResult",
    "FingerprintResult",
    "FilterResult",
    "SimilarityResult",
    "PubChemClient",
    "LookupResult",
    "lookup_detailed",
    "PubChemCompound",
    "DatabaseManager",
]

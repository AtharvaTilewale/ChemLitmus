"""Structure retrieval and generation commands."""

import concurrent.futures as cf
from collections import Counter
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import List, Optional
import re
import hashlib
import typer
from rich.markup import escape
from rich.table import Table
from rich.progress import Progress, SpinnerColumn, TextColumn, BarColumn, TaskProgressColumn

from chemlitmus import (
    lookup, lookup_detailed, download_structure, generate_structure, validate_smiles,
    validate_reaction, generate_conformers, augment_smiles, map_atoms,
)
from chemlitmus.utils.parsers import parse_compounds_file
from chemlitmus.cli._app import app, console


def _sanitize_name_for_filename(name: str) -> str:
    """Generate a clean, filesystem-safe filename stem."""
    clean = re.sub(r'[\\/*?:"<>|]', '_', str(name).strip())
    clean = re.sub(r'_+', '_', clean).strip('_')
    if not clean:
        clean = "compound"
    if len(clean) > 40:
        short_hash = hashlib.md5(str(name).encode("utf-8")).hexdigest()[:8]
        clean = clean[:30] + "_" + short_hash
    return clean

def _match_note(compound) -> str:
    """How a query was matched, when not as written: " (matched as 'X': cleaned spelling)"."""
    if compound is None or not compound.match_method:
        return ""
    name = f"matched as '{compound.matched_name}': " if compound.matched_name else "structure from "
    return f" ({name}{compound.match_method})"

def _resolve_smiles_for_query(query_str: str, offline: bool = False) -> tuple[Optional[str], Optional[int], Optional[str]]:
    """
    Resolve SMILES, CID, and compound title for a query string.
    Returns (smiles, cid, title).

    With ``offline=True`` a valid SMILES is accepted as-is and PubChem is never contacted;
    a name or CID still requires a lookup and returns (None, None, None) if unresolved offline.
    """
    val = validate_smiles(query_str)
    if val.is_valid and val.canonical_smiles:
        if offline:
            return val.canonical_smiles, None, val.canonical_smiles
        # Query itself is a valid SMILES string
        # Check if CID can also be found in cache/PubChem without failing if not found
        compound = lookup(val.canonical_smiles, use_cache=True)
        cid = compound.cid if compound else None
        title = (compound.iupac_name or val.canonical_smiles) if compound else val.canonical_smiles
        return val.canonical_smiles, cid, title
    if offline:
        return None, None, None

    # Not directly a SMILES; lookup in PubChem/cache
    compound = lookup(query_str, use_cache=True)
    if compound:
        smi = compound.canonical_smiles or compound.isomeric_smiles
        return smi, compound.cid, compound.iupac_name or query_str

    return None, None, None

_GEN_FORMATS = ("sdf", "mol", "pdb")


@dataclass
class _Fetched:
    """What happened to one query: ``status`` is downloaded, generated, skipped or failed."""

    status: str
    detail: str
    path: Optional[Path] = None
    note: str = ""

    def log_line(self, query: str) -> str:
        tag = {"downloaded": "[DOWNLOADED]", "generated": "[GENERATED] ", "skipped": "[SKIPPED]   "}.get(self.status, "[FAILED]    ")
        return f"{tag} Query: '{query}' -> {self.detail}{self.note}"


def _generate(smiles: str, stem: str, title: str, *, fmt: str, dimension: str, output_dir: Path, force: bool, note: str = "") -> _Fetched:
    out_path = output_dir / f"{stem}_{dimension}.{fmt}"
    status = generate_structure(smiles, out_path, format=fmt, dimension=dimension, force=force, title=title)
    if status == "Generated":
        return _Fetched("generated", f"Generated locally to {out_path.name}", out_path, note)
    if "Skipped" in status:
        return _Fetched("skipped", f"{status} ({out_path.name})", out_path, note)
    return _Fetched("failed", status)


def _parse_sources(sources: Optional[str]) -> List[str]:
    """Databases to fall back on, PubChem excluded (it is always asked first)."""
    from chemlitmus.providers import PROVIDERS, expand_sources

    if not sources:
        return []
    keys = [s.strip().lower() for s in sources.split(",") if s.strip()]
    bad = [k for k in keys if k != "all" and k not in PROVIDERS]
    if bad:
        raise ValueError(f"Unknown source(s) {bad}. Available: {sorted(PROVIDERS)} or 'all'")
    if "all" not in keys:
        for k in keys:
            reason = PROVIDERS[k].unavailable_reason()
            if reason:
                raise ValueError(reason)
    return [k for k in expand_sources(keys) if k != "pubchem"]


def _from_databases(query: str, inchikey: Optional[str], sources: List[str]):
    """``(record, note)`` with a structure for ``query`` from other databases, or ``(None, why not)``.

    A record found by name is used only if its name is the query, or if at least two databases
    return that structure: a loose text match can name a derivative. A record found by InChIKey
    (when OPSIN parsed the name) or by the database's own identifier is used as it is.
    """
    from chemlitmus.providers import get_provider, resolve
    from chemlitmus.providers.base import same_name

    try:
        res = resolve(inchikey or query, sources=sources, query_type="inchikey" if inchikey else "auto", unichem=False, timeout=30.0)
    except Exception as exc:  # a provider bug must not stop a batch
        return None, f"other databases failed ({type(exc).__name__}: {exc})"
    recs = [r for r in res.records if r.smiles]
    if not recs:
        errors = [f"{o.source}: {o.error}" for o in res.outcomes if o.status == "error"]
        why = "not found in " + ", ".join(res.sources_requested)
        return None, why + (f" ({'; '.join(errors)})" if errors else "")
    shared = sum(1 for r in recs if r.inchikey and r.inchikey == res.consensus_inchikey)
    trusted = [r for r in recs if inchikey or get_provider(r.source).looks_like_id(query) or same_name(query, r.name, *r.synonyms)
               or (shared >= 2 and r.inchikey == res.consensus_inchikey)]
    if not trusted:
        seen = "; ".join(f"{r.source} {r.source_id} '{r.name}'" for r in recs)
        return None, f"other databases only matched other names ({seen}), not used"
    pick = next((r for r in trusted if r.inchikey == res.consensus_inchikey), trusted[0])
    note = f" (structure from {pick.source} {pick.source_id})"
    if res.agreement == "disagree":
        note += f"; databases disagree ({res.disagreement or 'different structures'}), used the consensus"
    return pick, note


def _fetch_one(query: str, *, gen: Optional[str], fmt: str, dimension: str, output_dir: Path, force: bool, sources: List[str]) -> _Fetched:
    """Download, or build, the structure for one query."""
    opts = dict(fmt=fmt, dimension=dimension, output_dir=output_dir, force=force)
    if gen == "all":
        smi, cid_val, title = _resolve_smiles_for_query(query, offline=True)
        if not smi:
            return _Fetched("failed", "Not a valid SMILES; --gen all works offline, so names and CIDs cannot be resolved")
        return _generate(smi, str(cid_val) if cid_val else _sanitize_name_for_filename(query), title, **opts)

    target_cid = int(query) if query.isdigit() else None
    result = compound = None
    if target_cid is None:
        result = lookup_detailed(query, use_cache=True)
        compound = result.compound
        if compound and compound.cid:
            target_cid = compound.cid
    note = _match_note(compound)

    if target_cid:
        status = download_structure(target_cid, fmt, dimension, str(output_dir), force)
        path = output_dir / f"{target_cid}_{dimension}.{fmt}"
        if status == "Downloaded":
            return _Fetched("downloaded", f"CID {target_cid} -> Downloaded from PubChem", path, note)
        if "Skipped" in status:
            return _Fetched("skipped", f"CID {target_cid} -> {status}", path, note)
        problem = f"CID {target_cid}: {status}"
    else:
        problem = result.reason or "Not found in PubChem"

    can_generate = fmt in _GEN_FORMATS
    smiles = (compound.canonical_smiles or compound.isomeric_smiles) if compound else None
    if gen == "missing" and can_generate:
        if not smiles:
            val = validate_smiles(query)
            smiles = val.canonical_smiles if val.is_valid else None
        if smiles:
            stem = str(target_cid) if target_cid else _sanitize_name_for_filename(query)
            title = (compound.iupac_name if compound else None) or query
            return _generate(smiles, stem, title, note=" (PubChem unavailable)" + note, **opts)

    # A CID belongs to PubChem; a compound PubChem holds needs no other database.
    if sources and can_generate and not query.isdigit() and not (compound and compound.cid):
        rec, why = _from_databases(query, compound.inchikey if compound else None, sources)
        if rec is not None:
            stem = _sanitize_name_for_filename(f"{rec.source}_{rec.source_id}")
            return _generate(rec.smiles, stem, rec.name or query, note=why, **opts)
        problem += f"; {why}"
    if result is not None and result.suggestions:
        problem += ". Similar PubChem names (not used): " + "; ".join(result.suggestions)

    if smiles and gen != "missing" and can_generate:
        problem += ". Use --gen missing to generate it locally"
    return _Fetched("failed", problem)


@app.command()
def download(
    query: Optional[str] = typer.Argument(None, help="PubChem CID, SMILES, or compound name"),
    input_file: Optional[Path] = typer.Option(None, "--file", "-i", help="Batch download from file (CSVs, TSV, XLSX, SMI, SDF)"),
    format: str = typer.Option("sdf", "--format", "-f", help="Structure format (sdf, mol, pdb, png)"),
    is_3d: bool = typer.Option(True, "--3d/--2d", help="Download/generate 3D structure (use --2d for 2D)"),
    output_dir: Path = typer.Option(Path("structures"), "--output-dir", "-o", help="Output directory"),
    force: bool = typer.Option(False, "--force", help="Overwrite existing files (disables resume)"),
    gen: Optional[str] = typer.Option(
        None,
        "--gen",
        "-g",
        help="Structure generation mode: 'all' (generate all locally from SMILES) or 'missing' (generate only when not in PubChem/database)",
    ),
    sources: Optional[str] = typer.Option(
        None, "--sources", "-s",
        help="When PubChem has no record, look the name up in these databases and build the structure from their SMILES: "
             "coconut, lotus, chembl, chebi, kegg, chemspider (needs an API key), or all.",
    ),
) -> None:
    """Download chemical structures from PubChem or generate 2D/3D structures locally from SMILES."""
    if not query and not input_file:
        console.print("[red]✖ You must provide either a query (CID/SMILES/Name) or an --file input.[/red]")
        raise typer.Exit(code=1)

    if gen is not None:
        gen = gen.lower().strip()
        if gen not in ["all", "missing"]:
            console.print(f"[red]✖ Invalid value for --gen: '{gen}'. Allowed values are 'all' or 'missing'.[/red]")
            raise typer.Exit(code=1)

    fmt = format.lower().strip()
    dimension = "3d" if is_3d else "2d"

    if gen == "all" and fmt not in _GEN_FORMATS:
        console.print(f"[red]✖ Structure generation does not support format '{format}'. Supported formats: sdf, mol, pdb.[/red]")
        raise typer.Exit(code=1)
    try:
        source_keys = _parse_sources(sources)
    except ValueError as exc:
        console.print(f"[red]✖ {escape(str(exc))}[/red]")
        raise typer.Exit(code=1)
    if source_keys and gen == "all":
        console.print("[red]✖ --gen all works offline, so it cannot use --sources.[/red]")
        raise typer.Exit(code=1)
    if source_keys and fmt not in _GEN_FORMATS:
        console.print(f"[red]✖ Structures from other databases are built locally, which supports sdf, mol and pdb, not '{format}'.[/red]")
        raise typer.Exit(code=1)

    output_dir.mkdir(parents=True, exist_ok=True)
    fetch = partial(_fetch_one, gen=gen, fmt=fmt, dimension=dimension, output_dir=output_dir, force=force, sources=source_keys)

    if query:
        query_str = str(query).strip()
        action = "Generating" if gen == "all" else "Downloading"
        with console.status(f"[bold green]{action} {dimension.upper()} {fmt.upper()} for '{escape(query_str)}'...[/bold green]"):
            res = fetch(query_str)
        if res.status in ("downloaded", "generated"):
            console.print(f"[green]✔[/green] Successfully {res.status} to [cyan]{res.path}[/cyan]{escape(res.note)}")
        elif res.status == "skipped":
            console.print(f"[blue]ℹ[/blue] {escape(res.detail)}")
        else:
            console.print(f"[red]✖[/red] '{escape(query_str)}': {escape(res.detail)}")
            raise typer.Exit(code=1)

    if input_file:
        if not input_file.exists():
            console.print(f"[red]✖ Input file not found: {input_file}[/red]")
            raise typer.Exit(code=1)

        report_file = output_dir / f"{input_file.stem}_download_report.log"
        try:
            queries = [str(q).strip() for q in dict.fromkeys(parse_compounds_file(input_file))]
        except Exception as e:
            console.print(f"[red]✖ Failed to parse input file: {e}[/red]")
            raise typer.Exit(code=1)

        action_desc = "generating" if gen == "all" else "downloading/generating" if gen or source_keys else "downloading"
        console.print(f"[blue]ℹ[/blue] Batch {action_desc} structures for {len(queries)} unique compounds...")

        results: List[Optional[_Fetched]] = [None] * len(queries)
        with Progress(SpinnerColumn(), TextColumn("[progress.description]{task.description}"), BarColumn(), TaskProgressColumn(),
                      console=console) as progress, cf.ThreadPoolExecutor(max_workers=1 if gen == "all" else 4) as pool:
            task = progress.add_task("[cyan]Processing structures...", total=len(queries))
            futures = {pool.submit(fetch, q): i for i, q in enumerate(queries)}
            for fut in cf.as_completed(futures):
                i = futures[fut]
                try:
                    results[i] = fut.result()
                except Exception as exc:  # one bad entry must not lose the rest of the batch
                    results[i] = _Fetched("failed", f"{type(exc).__name__}: {exc}")
                progress.advance(task)

        report_file.write_text("\n".join(r.log_line(q) for q, r in zip(queries, results)), encoding="utf-8")
        counts = Counter(r.status for r in results)

        console.print("\n[green]✔[/green] Batch processing complete!")
        console.print(f"    Downloaded: [green]{counts['downloaded']}[/green]")
        if gen or source_keys:
            console.print(f"    Generated:  [green]{counts['generated']}[/green]")
        console.print(f"    Skipped (Already exist): [blue]{counts['skipped']}[/blue]")
        console.print(f"    Failed/Not Found:        [red]{counts['failed']}[/red]")
        console.print(f"    Saved in: [cyan]{output_dir}[/cyan]")
        console.print(f"    Report log saved to: [cyan]{report_file}[/cyan]")

@app.command(name="conformers")
def conformers_cmd(
    smiles: str = typer.Argument(..., help="Input SMILES string."),
    num: int = typer.Option(50, "--num-conformers", "--num", "-n", help="Number of conformers to generate."),
    output: Optional[Path] = typer.Option(None, "--output", "-o", help="Output .sdf file (default: conformers.sdf)."),
) -> None:
    """Generate multiple 3D conformers for a molecule (ETKDG + MMFF)."""
    if output is None:
        output = Path("conformers.sdf")
    if output.suffix.lower() != ".sdf":
        console.print("[red]Error:[/red] Output file must have an .sdf extension.")
        raise typer.Exit(code=1)
        
    with console.status(f"[bold green]Generating {num} conformers...[/bold green]"):
        result = generate_conformers(smiles, num_conformers=num, output_sdf=str(output))
        
    if result.error:
        console.print(f"[red]Error:[/red] {result.error}")
        raise typer.Exit(code=1)
        
    console.print(f"\n[bright_green]Success![/bright_green] Generated {result.num_generated} optimized 3D conformers.")
    console.print(f"Saved to: [bright_cyan]{output}[/bright_cyan]")

@app.command(name="reaction")
def reaction_cmd(
    smiles: str = typer.Argument(..., help="Reaction SMILES (SMIRKS) string (e.g., A.B>>C)"),
) -> None:
    """Validate and analyze a Reaction SMILES (SMIRKS)."""
    result = validate_reaction(smiles)
    
    if not result.is_valid:
        console.print(f"[red]Error:[/red] {result.error}")
        raise typer.Exit(code=1)
        
    table = Table(title="Reaction SMILES Analysis", show_lines=True)
    table.add_column("Property", style="dim")
    table.add_column("Value", style="bright_cyan")
    
    table.add_row("Input", result.input_smiles)
    table.add_row("Reactants", str(result.num_reactants))
    table.add_row("Agents", str(result.num_agents))
    table.add_row("Products", str(result.num_products))
    
    console.print(table)
    console.print("[green]Reaction is perfectly valid![/green]")

@app.command(name="atommap")
def atommap_cmd(
    smiles: str = typer.Argument(..., help="Input SMILES string to map."),
) -> None:
    """Assign unique atom map numbers to all atoms in a molecule."""
    result = map_atoms(smiles)
    
    if not result.success:
        console.print(f"[red]Error:[/red] {result.error}")
        raise typer.Exit(1)
        
    console.print(f"\n[dim]Input:[/dim]  {smiles}")
    console.print(f"[dim]Mapped:[/dim] [bright_cyan]{result.mapped_smiles}[/bright_cyan]\n")

@app.command(name="augment")
def augment_cmd(
    smiles: str = typer.Argument(..., help="Input SMILES string to augment."),
    num: int = typer.Option(5, "--num", "-n", help="Number of augmented SMILES to generate."),
) -> None:
    """Generate uncanonical/randomized SMILES strings for data augmentation."""
    result = augment_smiles(smiles, num_augmentations=num)
    
    if not result.success:
        console.print(f"[red]Error:[/red] {result.error}")
        raise typer.Exit(1)
        
    console.print(f"\n[dim]Input:[/dim] {smiles}")
    console.print(f"[bold green]Generated {len(result.augmented_smiles)} variations:[/bold green]")
    
    for i, s in enumerate(result.augmented_smiles, 1):
        console.print(f"  {i}. [bright_cyan]{s}[/bright_cyan]")

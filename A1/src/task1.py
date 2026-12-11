import json
import os
import time
from datetime import date
import pandas as pd
import requests

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.join(BASE_DIR, "..")

ALLOWED_SPECIES = {
    "Homo sapiens",
    "Mus musculus",
    "Rattus norvegicus",
    "Bos taurus",
    "Gallus gallus",
    "Xenopus laevis",
    "Danio rerio",
    "Drosophila melanogaster",
}

SPECIES_IDS = {
    "Homo sapiens": 9606,
    "Mus musculus": 10090,
    "Rattus norvegicus": 10116, 
    "Bos taurus": 9913,
    "Gallus gallus": 9031,
    "Xenopus laevis": 8355,
    "Danio rerio": 7955,
    "Drosophila melanogaster": 7227,
}


def save_json(data, folder, filename):
    output_dir = os.path.join(PROJECT_DIR, "data", folder)
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, filename)
    with open(filepath, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    return filepath


def retrieve_ppi_string(target_protein):
    """
    Task 1.1: Return a pandas DataFrame of human interaction partners
    in STRING with combined score >= 0.7, highest score first.
    """
    url = "https://string-db.org/api/json/interaction_partners"
    params = {
        "identifiers": target_protein,
        "species": 9606,
        "required_score": 700,
        "limit": 200,
        "caller_identity": "secb3103_assignment",
    }

    response = requests.get(url, params=params, timeout=30)
    time.sleep(1)  # Appendix A: wait 1 second between STRING requests
    response.raise_for_status()

    raw_data = response.json()
    today = date.today().isoformat()
    save_json(raw_data, "string", f"{target_protein.lower()}_ppi_{today}.json")

    df = pd.DataFrame(raw_data)
    if df.empty:
        return df

    df = df[df["score"] >= 0.7].sort_values(
        by="score", ascending=False, kind="mergesort"
    ).reset_index(drop=True)

    return df


def extract_gene_names(entry):
    """Collect primary and synonym gene names from a UniProt entry."""
    names = set()
    for gene_obj in entry.get("genes", []):
        primary = gene_obj.get("geneName", {}).get("value")
        if primary:
            names.add(primary.upper())
        for syn in gene_obj.get("synonyms", []):
            val = syn.get("value")
            if val:
                names.add(val.upper())
    return names


def query_uniprot(query, size=10):
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": query,
        "format": "json",
        "size": size,
    }
    response = requests.get(url, params=params, timeout=30)
    time.sleep(1)
    response.raise_for_status()
    return response.json().get("results", [])


def find_exact_uniprot_entry(gene_name, taxon_id):
    """Return the first reviewed UniProt entry matching exact gene name in taxon_id."""
    results = query_uniprot(
        f"gene_exact:{gene_name} AND reviewed:true AND organism_id:{taxon_id}",
        size=5,
    )
    target = gene_name.upper()
    for entry in results:
        if target in extract_gene_names(entry):
            return entry
    return None


def is_valid_protein(gene_name):
    """
    Task 1.2: Check human sequence <= 1,000 residues and reviewed UniProt
    entry with the same gene name in at least 3 of the 8 target species.
    """
    try:
        human_entry = find_exact_uniprot_entry(gene_name, 9606)
        if not human_entry:
            return False

        length = human_entry.get("sequence", {}).get("length", 0)
        if length == 0 or length > 1000:
            return False

        results = query_uniprot(
            f"gene_exact:{gene_name} AND reviewed:true",
            size=100,
        )
        target = gene_name.upper()
        species_found = set()

        for entry in results:
            organism = entry.get("organism", {}).get("scientificName")
            if organism in ALLOWED_SPECIES and target in extract_gene_names(entry):
                species_found.add(organism)

        return len(species_found) >= 3

    except Exception as exc:
        print(f"Error checking {gene_name}: {exc}")
        return False


def get_protein_family(gene_name):
    """Task 1.3: Retrieve reviewed UniProt sequences across the 8 species."""
    family = {}
    for species_name, taxon_id in SPECIES_IDS.items():
        try:
            entry = find_exact_uniprot_entry(gene_name, taxon_id)
            if not entry:
                continue

            family[species_name] = {
                "accession": entry["primaryAccession"],
                "length": entry["sequence"]["length"],
                "sequence": entry["sequence"]["value"],
            }
        except Exception as exc:
            print(f"Error fetching {gene_name} ({species_name}): {exc}")

    return family


def retrieve_network_string(proteins):
    """Task 1.4: Retrieve all interactions among the 21 proteins at >= 0.7."""
    url = "https://string-db.org/api/json/network"
    identifiers = "%0d".join(proteins)
    params = {
        "identifiers": identifiers,
        "species": 9606,
        "required_score": 700,
        "caller_identity": "secb3103_assignment",
    }

    response = requests.get(url, params=params, timeout=30)
    time.sleep(1)  # Appendix A: wait 1 second between STRING requests
    response.raise_for_status()

    network_data = response.json()
    today = date.today().isoformat()
    save_json(network_data, "network", f"network_{today}.json")

    return network_data


if __name__ == "__main__":
    SEED_PROTEIN = "GSK3B"
    today = date.today().isoformat()

    # Task 1.1
    df = retrieve_ppi_string(SEED_PROTEIN)
    print(f"Retrieved {len(df)} STRING partners for {SEED_PROTEIN}")

    # Extract partner names safely in STRING score order (excluding seed itself)
    partners = []
    seen = {SEED_PROTEIN.upper()}
    for _, row in df.iterrows():
        a = str(row.get("preferredName_A", "")).strip()
        b = str(row.get("preferredName_B", "")).strip()
        partner = b if a.upper() == SEED_PROTEIN.upper() else a
        if partner and partner.upper() not in seen:
            seen.add(partner.upper())
            partners.append(partner)

    # Task 1.2
    valid_proteins = []
    for protein in partners:
        print(f"Checking {protein}...")
        if is_valid_protein(protein):
            valid_proteins.append(protein)
            print(f"  Valid ({len(valid_proteins)}/20): {protein}")
        if len(valid_proteins) == 20:
            break

    if len(valid_proteins) < 20:
        print(f"Warning: only found {len(valid_proteins)} valid partners (expected 20).")

    all_proteins = [SEED_PROTEIN] + valid_proteins
    print("\nAll 21 Proteins:", all_proteins)
    save_json(all_proteins, "processed", f"valid_proteins_{today}.json")

    # Task 1.3
    for protein in all_proteins:
        print(f"\nDownloading family for {protein}...")
        family = get_protein_family(protein)
        print(f"  Retrieved {len(family)} species")
        save_json(family, "families", f"{protein}_{today}.json")

    # Task 1.4
    print("\nRetrieving STRING network among all 21 proteins...")
    network_data = retrieve_network_string(all_proteins)
    network_df = pd.DataFrame(network_data)
    print(network_df.head())
    print(f"Retrieved {len(network_data)} network interactions")

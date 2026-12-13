"""Optional NCBI import (needs internet). Off unless the user turns the toggle on."""
from Bio import Entrez

from .parser import SeqError


def fetch_genbank(accession, email):
    if not email or "@" not in email:
        raise SeqError("NCBI asks for an email address with every request.")
    Entrez.email = email
    try:
        h = Entrez.efetch(db="nuccore", id=accession.strip(), rettype="gbwithparts", retmode="text")
        text = h.read()
        h.close()
    except Exception as e:
        raise SeqError(f"NCBI fetch failed (internet? wrong accession?): {e}")
    if not text.strip().startswith("LOCUS"):
        raise SeqError("NCBI returned no GenBank record for that accession.")
    return text.encode()

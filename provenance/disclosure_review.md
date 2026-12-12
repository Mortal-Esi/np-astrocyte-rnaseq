# Disclosure review of the proposed payload

Candidate review date: 12 December 2026. Scope: the staged release files and the 241 tracked paths at the baseline commit. Candidate files were selected individually or by explicit scientific output class. Full archives were inspected for nested Office/ZIP content, gzip text, PDF text/streams, and raster metadata. The scan checked common GitHub, cloud and service key formats, private key headers, credential-bearing URLs, literal credential assignments, email addresses and personal machine paths. It recorded match types and filenames without copying possible secrets into the audit.

| Finding | Disposition |
|---|---|
| No credential pattern in the staged scientific files | No credentials were identified in the candidate review. Automated pattern matching cannot certify historical Git objects, upstream sites or arbitrary binary content. |
| Correspondence address and affiliation in the named paper | The v1.4.0 public payload excludes both the document and its editable XML. Author name and ORCID are retained for attribution. |
| Upstream MultiQC HTML | Excluded. It contained machine-specific paths. Two candidate token assignments were inspected and resolved to references to a JavaScript map configuration property in bundled code. The underlying per-sample QC metrics and regeneration instructions are provided. |
| Publisher policy link in the release notes | A home-directory pattern matched part of an NCBI policy URL. It identifies a public web path. |
| Cover letters in historical records | Cover-letter files were found in the baseline tracked tree and in the v1.3.0 and v1.3.1 Zenodo archives. Excluding them from the new archive affects only this release. |
| Private and unnecessary artifacts | The candidate excludes journal correspondence, portal packets/screenshots, reviewer responses, working notes, hidden state directories, software caches, raw header dumps containing contact fields and complete metadata XML when reduced scientific fields suffice. Some original sequencing header and accession information in the scientific audit is needed for provenance. |

See the staged file list and its external integrity digest for the exact review boundary. Review of material retained in Git or Zenodo history would be a separate action.

Final packaging compared all included scientific file hashes against the candidate and checked new public files and archive membership for editorial text, contacts, private paths and credential patterns. These checks cover the distributed files. Historical releases have separate inventories.

// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: OpenMS developers $
// $Authors: OpenMS developers $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/PEFFFile.h>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace OpenMS;
using namespace std;

/**
@page TOPP_PEFFGenerator PEFFGenerator

@brief Generates a PEFF (PSI Extended FASTA Format) protein database from a reference genome and variant calls (VCF / ClinVar).

This tool supports proteogenomics and clinical proteomics workflows: it reads a
reference genome (FASTA), a gene annotation (GFF3), and variant calls (VCF, e.g.
a subset of the ClinVar VCF or a patient-specific VCF), projects the variants onto
the coding sequences of the annotated transcripts, and writes a PEFF file in which
each protein entry carries its variants as PEFF annotations
(\c \\VariantSimple for amino acid substitutions, \c \\VariantComplex for in-frame
indels and frameshifts). Downstream tools (e.g. search engines with PEFF support)
can then expand the annotated variants into variant peptide sequences.

<B>Inputs:</B>
- reference genome in FASTA format (contig names must match the VCF CHROM names)
- gene annotation in GFF3 format (gene / mRNA / CDS features; per gene the
  transcript with the longest CDS is used)
- variants in VCF format (plain text; bgzipped VCF is not supported yet).
  ClinVar subsets can be exported as VCF, e.g. via NCBI E-utilities
  (efetch with db=clinvar, rettype=vcff, query like
  <tt>BRCA1[gene] AND pathogenic[CLNSIG]</tt>) or by filtering the bulk ClinVar
  VCF (ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz) by GENEINFO.

<B>Variant consequence model (v1):</B>
- SNVs are projected onto the CDS and translated with the standard genetic code
  (NCBI translation table 1); synonymous variants are skipped unless
  -include_synonymous is set
- small indels/MNVs are normalized (shared prefix/suffix stripped) and emitted as
  PEFF complex variants; frameshifts are emitted with the new C-terminal tail up
  to the first stop codon
- variants outside the CDS of the selected transcript, with a REF mismatch
  against the genome, or on unknown contigs are skipped (and counted in the log)

@note The VCF contig names must match the FASTA identifiers and the assembly must
match (e.g. GRCh38 for both); mismatches are reported, not silently lifted over.

<CENTER>
<table>
<tr>
<th ALIGN = "center"> potential predecessor tools </td>
<td VALIGN="middle" ROWSPAN=1> external (e.g. ClinVar E-utilities / VCFtools) </td>
<th ALIGN = "center"> potential successor tools </td>
</tr>
<tr>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> PEFFGenerator </td>
<td VALIGN="middle" ALIGN = "center" ROWSPAN=1> search engines with PEFF support (e.g. ProSE), PeptideIndexer </td>
</tr>
</table>
</CENTER>
*/

namespace {

/// NCBI translation table 1 (standard genetic code), codon index = b0*16 + b1*4 + b2 with bases ordered T,C,A,G
const char* CODON_TABLE_1 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

int baseIndex_(char b)
{
  switch (std::toupper(static_cast<unsigned char>(b)))
  {
    case 'T': return 0;
    case 'C': return 1;
    case 'A': return 2;
    case 'G': return 3;
    default: return -1;
  }
}

char translateCodon_(const string& codon)
{
  int i = baseIndex_(codon[0]) * 16 + baseIndex_(codon[1]) * 4 + baseIndex_(codon[2]);
  if (i < 0) return 'X';
  return CODON_TABLE_1[i];
}

string translate_(const string& cds)
{
  string prot;
  prot.reserve(cds.size() / 3);
  for (size_t i = 0; i + 2 < cds.size(); i += 3)
  {
    prot += translateCodon_(cds.substr(i, 3));
  }
  return prot;
}

char complement_(char b)
{
  switch (std::toupper(static_cast<unsigned char>(b)))
  {
    case 'A': return 'T';
    case 'T': return 'A';
    case 'C': return 'G';
    case 'G': return 'C';
    default: return 'N';
  }
}

string reverseComplement_(string s)
{
  std::reverse(s.begin(), s.end());
  for (char& c : s) c = complement_(c);
  return s;
}

string toUpper_(string s)
{
  for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return s;
}

struct CdsSegment
{
  string seqid;
  Int start = 0, end = 0; // 1-based inclusive genomic coordinates
};

struct Transcript
{
  string gene;
  string id;
  string seqid;
  char strand = '+';
  vector<CdsSegment> cds; // sorted ascending by start
  string cds_seq;
  string protein;
};

struct Variant
{
  string seqid;
  Int pos = 0; // 1-based
  string ref, alt;
  map<string, string> info;
};

/// Amino-acid level consequence of a variant on a transcript
struct AaChange
{
  Size aa_pos = 0;        // 1-based protein position of first affected residue
  string replacement;     // replacement amino acids (single aa for SNV)
  bool frameshift = false;
  bool stop_gained = false;
  bool synonymous = false;
};

/// load genome FASTA into contig -> sequence (uppercase)
void loadGenome_(const string& filename, map<string, string>& genome)
{
  vector<FASTAFile::FASTAEntry> entries;
  FASTAFile().load(filename, entries);
  for (const auto& e : entries)
  {
    genome[e.identifier] = toUpper_(e.sequence);
  }
}

map<string, string> parseGffAttributes_(const string& attr)
{
  map<string, string> out;
  vector<string> parts;
  StringUtils::split(attr, ';', parts);
  for (const auto& p : parts)
  {
    auto kv = p.find('=');
    if (kv != string::npos)
    {
      out[p.substr(0, kv)] = p.substr(kv + 1);
    }
  }
  return out;
}

/// parse GFF3 and build one Transcript per gene (longest CDS wins)
vector<Transcript> loadTranscripts_(const string& filename)
{
  ifstream in(filename);
  if (!in.is_open())
  {
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
  }
  map<string, string> gene_name;            // gene ID -> Name
  map<string, string> tx_parent;            // transcript ID -> parent gene ID
  map<string, vector<CdsSegment>> tx_cds;   // transcript ID -> CDS segments
  map<string, pair<string, char>> tx_meta;  // transcript ID -> (seqid, strand)

  string line;
  while (getline(in, line))
  {
    if (line.empty() || line[0] == '#') continue;
    vector<string> col;
    StringUtils::split(line, '\t', col);
    if (col.size() < 9) continue;
    const string& type = col[2];
    auto attr = parseGffAttributes_(col[8]);
    if (type == "gene")
    {
      string id = attr.count("ID") ? attr["ID"] : "";
      string name = attr.count("Name") ? attr["Name"] : id;
      if (!id.empty()) gene_name[id] = name;
    }
    else if (type == "mRNA" || type == "transcript")
    {
      string id = attr.count("ID") ? attr["ID"] : "";
      if (!id.empty())
      {
        tx_parent[id] = attr.count("Parent") ? attr["Parent"] : "";
        tx_meta[id] = {col[0], col[6].empty() ? '+' : col[6][0]};
      }
    }
    else if (type == "CDS")
    {
      string parent = attr.count("Parent") ? attr["Parent"] : "";
      if (parent.empty()) continue;
      tx_cds[parent].push_back({col[0], stoi(col[3]), stoi(col[4])});
      tx_meta[parent] = {col[0], col[6].empty() ? '+' : col[6][0]};
    }
  }

  // group transcripts by gene; if CDS parents are genes directly, treat them as single-exon-set transcripts
  map<string, vector<string>> gene_txs; // gene name -> transcript IDs
  for (const auto& [tx, parent] : tx_parent)
  {
    string gene_id = parent;
    // parent may be a gene ID; resolve to gene name
    string gname = gene_name.count(gene_id) ? gene_name[gene_id] : gene_id;
    if (tx_cds.count(tx)) gene_txs[gname].push_back(tx);
  }
  // CDS features whose Parent is a gene ID directly (no mRNA level)
  for (const auto& [parent, segs] : tx_cds)
  {
    if (tx_parent.count(parent)) continue; // already handled via mRNA
    string gname = gene_name.count(parent) ? gene_name[parent] : parent;
    gene_txs[gname].push_back(parent);
  }

  vector<Transcript> out;
  for (auto& [gname, txs] : gene_txs)
  {
    // pick transcript with longest CDS
    string best;
    Size best_len = 0;
    for (const auto& tx : txs)
    {
      Size len = 0;
      for (const auto& s : tx_cds[tx]) len += s.end - s.start + 1;
      if (len > best_len) { best_len = len; best = tx; }
    }
    if (best.empty() || best_len == 0 || best_len % 3 != 0)
    {
      continue; // skip genes without a clean CDS
    }
    Transcript t;
    t.gene = gname;
    t.id = best;
    t.seqid = tx_meta[best].first;
    t.strand = tx_meta[best].second;
    t.cds = tx_cds[best];
    std::sort(t.cds.begin(), t.cds.end(), [](const CdsSegment& a, const CdsSegment& b) { return a.start < b.start; });
    out.push_back(t);
  }
  return out;
}

/// build CDS sequence and protein for a transcript given the genome
void buildTranscript_(Transcript& t, const map<string, string>& genome)
{
  auto it = genome.find(t.seqid);
  if (it == genome.end())
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                 "genome.at(t.seqid)",
                                 "contig '" + t.seqid + "' not found in genome FASTA");
  }
  const string& g = it->second;
  string s;
  for (const auto& c : t.cds)
  {
    if (c.end > (Int)g.size())
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   "c.end <= g.size()",
                                   "CDS segment " + t.seqid + ":" + std::to_string(c.start) + "-" + std::to_string(c.end) +
                                   " exceeds contig length " + std::to_string(g.size()));
    }
    s += g.substr(c.start - 1, c.end - c.start + 1);
  }
  if (t.strand == '-') s = reverseComplement_(s);
  t.cds_seq = s;
  t.protein = translate_(s);
  if (!t.protein.empty() && t.protein.back() == '*') t.protein.pop_back(); // reference proteins exclude the stop codon
}

/// 0-based offset of genomic position in the CDS sequence, or -1 if outside all CDS segments
Int cdsOffsetOf_(const Transcript& t, Int gpos)
{
  Int total = 0;
  for (const auto& c : t.cds) total += c.end - c.start + 1;
  Int acc = 0; // length of segments before current (ascending genomic order)
  for (const auto& c : t.cds)
  {
    Int seg_len = c.end - c.start + 1;
    if (gpos >= c.start && gpos <= c.end)
    {
      if (t.strand == '+') return acc + (gpos - c.start);
      // minus strand: cds = revComp(concat), index = total - 1 - (acc + gpos - c.start)
      return total - 1 - (acc + gpos - c.start);
    }
    acc += seg_len;
  }
  return -1;
}

/// project a VCF variant onto a transcript; returns false if not applicable
bool projectVariant_(const Variant& v, const Transcript& t, AaChange& out)
{
  const string& cds = t.cds_seq;
  if (v.ref.size() == 1 && v.alt.size() == 1) // SNV
  {
    Int off = cdsOffsetOf_(t, v.pos);
    if (off < 0 || off >= (Int)cds.size()) return false;
    char ref_base = std::toupper(static_cast<unsigned char>(v.ref[0]));
    char alt_base = std::toupper(static_cast<unsigned char>(v.alt[0]));
    if (t.strand == '-') { ref_base = complement_(ref_base); alt_base = complement_(alt_base); }
    if (std::toupper(static_cast<unsigned char>(cds[off])) != ref_base) return false; // REF mismatch
    string alt_cds = cds;
    alt_cds[off] = alt_base;
    Size codon_idx = off / 3;
    char ref_aa = translateCodon_(cds.substr(codon_idx * 3, 3));
    char alt_aa = translateCodon_(alt_cds.substr(codon_idx * 3, 3));
    out.aa_pos = codon_idx + 1;
    out.replacement = string(1, alt_aa);
    out.synonymous = (ref_aa == alt_aa);
    out.stop_gained = (alt_aa == '*');
    return true;
  }

  // indel / MNV: strip shared prefix and suffix (VCF left-anchored style)
  string ref = v.ref, alt = v.alt;
  Int pos = v.pos;
  while (ref.size() > 1 && alt.size() > 1 && ref.front() == alt.front()) { ref.erase(ref.begin()); alt.erase(alt.begin()); pos++; }
  while (ref.size() > 1 && alt.size() > 1 && ref.back() == alt.back()) { ref.pop_back(); alt.pop_back(); }
  Int cds_start = cdsOffsetOf_(t, pos);
  if (cds_start < 0) return false;
  string alt_ins = (t.strand == '-') ? reverseComplement_(alt) : alt;
  string ref_span = (t.strand == '-') ? reverseComplement_(ref) : ref;
  if (cds.substr(cds_start, ref_span.size()) != ref_span) return false; // REF mismatch
  Int len_diff = (Int)alt.size() - (Int)ref.size();
  string alt_cds = cds.substr(0, cds_start) + alt_ins + cds.substr(cds_start + ref_span.size());
  string alt_prot = translate_(alt_cds);
  Size aa_start = cds_start / 3 + 1;
  out.aa_pos = aa_start;
  if (len_diff % 3 == 0) // in-frame
  {
    Size ref_aa_len = ((Size)ref_span.size() + (cds_start % 3) + 2) / 3;
    Size aa_end = std::min((Size)(aa_start + ref_aa_len - 1), alt_prot.size());
    out.replacement = alt_prot.substr(aa_start - 1, aa_end - aa_start + 1);
  }
  else // frameshift: replacement runs to the new stop
  {
    out.replacement = alt_prot.substr(aa_start - 1);
    if (!out.replacement.empty() && out.replacement.back() == '*') out.replacement.pop_back();
    out.frameshift = true;
  }
  return true;
}

vector<Variant> loadVariants_(const string& filename, const map<string, string>& genome,
                             Size& n_skipped_contig, Size& n_skipped_symbolic)
{
  ifstream in(filename);
  if (!in.is_open())
  {
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
  }
  vector<Variant> out;
  string line;
  while (getline(in, line))
  {
    if (line.empty() || line[0] == '#') continue;
    vector<string> col;
    StringUtils::split(line, '\t', col);
    if (col.size() < 8) continue;
    if (genome.count(col[0]) == 0) { n_skipped_contig++; continue; }
    vector<string> alts;
    StringUtils::split(col[4], ',', alts);
    for (const auto& alt : alts)
    {
      if (alt.empty() || alt == "." || alt[0] == '<') { n_skipped_symbolic++; continue; }
      Variant v;
      v.seqid = col[0];
      v.pos = stoi(col[1]);
      v.ref = toUpper_(col[3]);
      v.alt = toUpper_(alt);
      vector<string> infos;
      StringUtils::split(col[7], ';', infos);
      for (const auto& kv : infos)
      {
        auto eq = kv.find('=');
        if (eq != string::npos) v.info[kv.substr(0, eq)] = kv.substr(eq + 1);
        else v.info[kv] = "true";
      }
      out.push_back(v);
    }
  }
  return out;
}

/// does the variant pass the gene and clinical-significance filters?
bool passesFilters_(const Variant& v, const string& gene,
                    const set<string>& genes_filter, const set<string>& sig_filter)
{
  if (!genes_filter.empty())
  {
    bool hit = genes_filter.count(gene) > 0;
    if (!hit && v.info.count("GENEINFO"))
    {
      // GENEINFO is "gene:transcript,..." pairs
      vector<string> parts;
      StringUtils::split(v.info.at("GENEINFO"), ',', parts);
      for (const auto& p : parts)
      {
        auto colon = p.find(':');
        if (colon != string::npos && genes_filter.count(p.substr(0, colon)) > 0) { hit = true; break; }
      }
    }
    if (!hit) return false;
  }
  if (!sig_filter.empty() && v.info.count("CLNSIG"))
  {
    // CLNSIG is a '/'-separated list (e.g. "Pathogenic/Likely_pathogenic"); match whole tokens
    vector<string> tokens;
    StringUtils::split(v.info.at("CLNSIG"), '/', tokens);
    bool hit = false;
    for (auto& tok : tokens)
    {
      for (char& c : tok) c = std::tolower(static_cast<unsigned char>(c));
      if (sig_filter.count(tok) > 0) { hit = true; break; }
    }
    if (!hit) return false;
  }
  return true;
}

} // namespace

//-------------------------------------------------------------
//TOPP application
//-------------------------------------------------------------

class TOPPPEFFGenerator : public TOPPBase
{
public:
  TOPPPEFFGenerator() :
    TOPPBase("PEFFGenerator", "Generates a PEFF protein database from a reference genome and VCF/ClinVar variants (proteogenomics).")
  {
  }

protected:
  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in_genome", "<file>", "", "Reference genome FASTA (contig names must match VCF CHROM).");
    registerInputFile_("in_annotation", "<file>", "", "Gene annotation in GFF3 format (gene/mRNA/CDS features).");
    registerInputFile_("in_variants", "<file>", "", "Variants in VCF format (plain text; e.g. a ClinVar subset exported via E-utilities or a patient VCF).");
    registerOutputFile_("out", "<file>", "", "Output PEFF file.");
    registerStringList_("genes", "<list>", StringList(), "Restrict output to these gene names (matches GFF3 Name and VCF GENEINFO). Empty = all genes.", false);
    registerStringList_("significance", "<list>", StringList(), "Keep only variants whose VCF CLNSIG contains one of these terms as a whole '/'-separated token, case-insensitive (e.g. 'Pathogenic' 'Likely_pathogenic' 'Uncertain_significance'). Empty = keep all.", false);
    registerFlag_("include_synonymous", "Also annotate synonymous variants (as custom annotation; they do not change the protein sequence).");
    registerIntOption_("max_variants_per_protein", "<n>", 500, "Maximum number of variant annotations per protein entry (safety cap).", false, true);
    setMinInt_("max_variants_per_protein", 1);
  }

  ExitCodes main_(int, const char**) override
  {
    string in_genome = getStringOption_("in_genome");
    string in_annotation = getStringOption_("in_annotation");
    string in_variants = getStringOption_("in_variants");
    string out = getStringOption_("out");
    // CLI passes list options as a single string; split on commas ourselves
    const StringList genes_list = getStringList_("genes");
    const StringList sig_list = getStringList_("significance");
    set<string> genes_filter;
    for (const auto& item : genes_list)
    {
      vector<string> parts;
      StringUtils::split(item, ',', parts);
      for (const auto& p : parts) if (!p.empty()) genes_filter.insert(p);
    }
    set<string> sig_filter;
    for (const auto& item : sig_list)
    {
      vector<string> parts;
      StringUtils::split(item, ',', parts);
      for (auto p : parts)
      {
        if (p.empty()) continue;
        for (char& c : p) c = std::tolower(static_cast<unsigned char>(c));
        sig_filter.insert(p);
      }
    }
    bool include_syn = getFlag_("include_synonymous");
    Int max_var = getIntOption_("max_variants_per_protein");

    writeLogInfo_("Loading genome: " + in_genome);
    map<string, string> genome;
    loadGenome_(in_genome, genome);

    writeLogInfo_("Loading annotation: " + in_annotation);
    vector<Transcript> transcripts = loadTranscripts_(in_annotation);
    for (auto& t : transcripts) buildTranscript_(t, genome);
    writeLogInfo_("Built " + std::to_string(transcripts.size()) + " transcript CDS/protein sequences");

    Size n_skipped_contig = 0, n_skipped_symbolic = 0;
    writeLogInfo_("Loading variants: " + in_variants);
    vector<Variant> variants = loadVariants_(in_variants, genome, n_skipped_contig, n_skipped_symbolic);
    writeLogInfo_("Loaded " + std::to_string(variants.size()) + " variant alleles" +
              (n_skipped_contig ? " (" + std::to_string(n_skipped_contig) + " skipped: unknown contig)" : "") +
              (n_skipped_symbolic ? " (" + std::to_string(n_skipped_symbolic) + " skipped: symbolic/missing ALT)" : ""));

    // index transcripts by contig for fast lookup
    map<string, vector<size_t>> by_contig;
    for (size_t i = 0; i < transcripts.size(); ++i) by_contig[transcripts[i].seqid].push_back(i);

    // collect variant annotations per transcript
    Size n_not_in_cds = 0, n_filtered = 0, n_synonymous = 0;
    vector<vector<AaChange>> changes(transcripts.size());
    vector<vector<string>> tags(transcripts.size()); // CLNSIG tag per change
    for (const auto& v : variants)
    {
      auto it = by_contig.find(v.seqid);
      if (it == by_contig.end()) continue;
      for (size_t ti : it->second)
      {
        Transcript& t = transcripts[ti];
        if (!passesFilters_(v, t.gene, genes_filter, sig_filter)) { n_filtered++; continue; }
        AaChange ch;
        if (!projectVariant_(v, t, ch)) { n_not_in_cds++; continue; }
        if (ch.synonymous)
        {
          n_synonymous++;
          if (!include_syn) continue;
        }
        string tag = v.info.count("CLNSIG") ? v.info.at("CLNSIG") : "";
        if (changes[ti].size() >= (size_t)max_var)
        {
          writeLogInfo_("Warning: variant cap (" + std::to_string(max_var) + ") reached for " + t.gene + "; dropping further variants");
          break;
        }
        changes[ti].push_back(ch);
        tags[ti].push_back(tag);
      }
    }

    writeLogInfo_("Projection summary: " + std::to_string(n_synonymous) + " synonymous, " +
              std::to_string(n_not_in_cds) + " outside CDS / REF mismatch, " + std::to_string(n_filtered) + " filtered out");

    // emit PEFF
    PEFFDatabaseMetadata header;
    header.version = "1.0";
    header.db_name = "PEFFGen";
    header.prefix = "PG";
    header.db_description = "Proteogenomic database generated from reference genome + VCF/ClinVar variants";
    header.db_sources = {"reference genome FASTA", "VCF variants (ClinVar-compatible)"};
    header.sequence_type = PEFFDatabaseMetadata::SequenceType::AA;

    vector<PEFFEntry> entries;
    for (size_t i = 0; i < transcripts.size(); ++i)
    {
      const Transcript& t = transcripts[i];
      if (!genes_filter.empty() && genes_filter.count(t.gene) == 0) continue;
      PEFFEntry e;
      e.prefix = "PG";
      e.identifier = "PG:" + t.gene + "_" + t.id; // identifier carries the full Prefix:DbUniqueId
      e.sequence = t.protein;
      e.gene_name = t.gene;
      e.protein_names = {t.gene};
      e.sequence_length = t.protein.size();
      for (size_t k = 0; k < changes[i].size(); ++k)
      {
        const AaChange& ch = changes[i][k];
        const string& tag = tags[i][k];
        if (ch.replacement.size() == 1 && !ch.frameshift)
        {
          e.simple_variants.emplace_back(ch.aa_pos, ch.replacement[0], tag);
        }
        else
        {
          Size end_pos = ch.frameshift ? t.protein.size() : ch.aa_pos + ch.replacement.size() - 1;
          e.complex_variants.emplace_back(ch.aa_pos, end_pos, ch.replacement, tag);
        }
      }
      entries.push_back(e);
    }
    header.number_of_entries = entries.size();

    writeLogInfo_("Writing " + std::to_string(entries.size()) + " PEFF entries to " + out);
    PEFFFile().store(out, entries, header);
    return EXECUTION_OK;
  }
};

int main(int argc, const char** argv)
{
  TOPPPEFFGenerator t;
  return t.main(argc, argv);
}

/// @endcond

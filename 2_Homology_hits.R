rm(list = ls())

### Libraries ----
library(tidyverse)
library(httr2)

Sys.setenv(PATH = paste(Sys.getenv("PATH"), path.expand("~/ncbi-blast-2.17.0+/bin"), sep = ":"))

### Paths ----
sh_faa   = "Input/SH.faa"
ref_csv  = "Input/Steroid_metabolizing_enzymes.csv"
out_path = "Output"
tmp_path = "blast_db"   # databases and intermediate files
dir.create(out_path, showWarnings = FALSE)
dir.create(tmp_path, showWarnings = FALSE)

### Thresholds ----
evalue_thresh = 1e-6
pident_thresh = 25
cov_thresh    = 50      # % of reference AND Sh protein aligned
max_targets   = 10      # Sh hits per reference enzyme
n_threads     = 8
sh_taxon      = 76947   # S. herbicidovorans in UniProt

### Functions ----
read_faa <- function(path) {
  tibble(line = read_lines(path)) %>%
    mutate(rec = cumsum(str_starts(line, ">"))) %>%
    group_by(rec) %>%
    summarise(header = str_remove(first(line), "^>"),
              seq    = str_to_upper(str_remove_all(str_c(line[-1], collapse = ""), "[^A-Za-z]")),
              .groups = "drop") %>%
    mutate(ID = str_extract(header, "^\\S+"))
}

write_faa <- function(ID, seq, path) write_lines(str_c(">", ID, "\n", seq), path)

blastp <- function(query_faa, subject_faa, max_t) {
  db   <- file.path(tmp_path, str_remove(basename(subject_faa), "\\.[^.]+$"))
  out  <- tempfile(fileext = ".tsv")
  cols <- c("qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore")
  system2("makeblastdb", c("-in", shQuote(subject_faa), "-dbtype", "prot", "-out", shQuote(db)), stdout = FALSE)
  system2("blastp", c("-query", shQuote(query_faa), "-db", shQuote(db), "-out", shQuote(out),
                      "-outfmt", shQuote(str_c("6 ", str_c(cols, collapse = " "))),
                      "-evalue", evalue_thresh, "-max_target_seqs", max_t, "-num_threads", n_threads))
  read_tsv(out, col_names = cols, col_types = "ccdddddd") %>%
    group_by(qseqid, sseqid) %>% slice_max(bitscore, n = 1, with_ties = FALSE) %>% ungroup()
}

### 1. Inputs ----
sh <- read_faa(sh_faa) %>%
  transmute(SH_ID = ID, SH_annotation = str_remove(header, "^\\S+\\s*"), seq)

ref <- read_csv(ref_csv, col_types = cols(.default = "c")) %>%
  filter(!is.na(Sequence)) %>%
  mutate(seq = str_to_upper(str_remove_all(Sequence, "[^A-Za-z]")),
         ref_ID = sprintf("R%03d", row_number()))

ref_faa <- file.path(tmp_path, "reference.faa")
write_faa(ref$ref_ID, ref$seq, ref_faa)

### 2. BLAST both directions ----
fwd <- blastp(ref_faa, sh_faa, max_targets)   # reference -> Sh
rev <- blastp(sh_faa, ref_faa, 5)             # Sh -> reference (reciprocal best hit)

best_fwd <- fwd %>% group_by(qseqid) %>% filter(bitscore == max(bitscore)) %>% ungroup() %>%
  transmute(ref_ID = qseqid, SH_ID = sseqid, b1 = TRUE)
best_rev <- rev %>% group_by(qseqid) %>% filter(bitscore == max(bitscore)) %>% ungroup() %>%
  transmute(ref_ID = sseqid, SH_ID = qseqid, b2 = TRUE)

hits <- fwd %>%
  transmute(ref_ID = qseqid, SH_ID = sseqid,
            seq_identity = round(pident, 1),
            ref_cov = pmin(100, round(length / qlen * 100, 1)),
            SH_cov  = pmin(100, round(length / slen * 100, 1)),
            evalue, bitscore) %>%
  filter(seq_identity >= pident_thresh, ref_cov >= cov_thresh, SH_cov >= cov_thresh) %>%
  left_join(best_fwd, by = c("ref_ID", "SH_ID")) %>%
  left_join(best_rev, by = c("ref_ID", "SH_ID")) %>%
  mutate(reciprocal_best_hit = !is.na(b1) & !is.na(b2)) %>%
  select(-b1, -b2)

### 3. UniProt accession + BV98 ----
up_file <- file.path(tmp_path, "uniprot_Sh_proteome.tsv")
if (!file.exists(up_file)) {
  req <- request("https://rest.uniprot.org/uniprotkb/stream") %>%
    req_url_query(query  = str_c("taxonomy_id:", sh_taxon),
                  fields = "accession,gene_names,gene_orf,gene_oln,sequence",
                  format = "tsv") %>%
    req_timeout(300)
  for (i in 1:5) {
    resp <- tryCatch(req_perform(req), error = function(e) NULL)
    if (!is.null(resp)) break
    message("UniProt attempt ", i, " failed")
    Sys.sleep(10 * i)
  }
  if (is.null(resp)) stop("UniProt not reachable, rerun later")
  write_file(resp_body_string(resp), up_file)
}

uniprot <- read_tsv(up_file, quote = "", col_types = cols(.default = "c")) %>%
  set_names(c("UniProt", "gene", "orf", "oln", "seq")) %>%
  mutate(BV98 = str_extract(paste(gene, orf, oln), "BV98_\\d+"))

hit_faa <- file.path(tmp_path, "SH_hits.faa")
up_faa  <- file.path(tmp_path, "uniprot_Sh.faa")
hit_sh  <- sh %>% filter(SH_ID %in% hits$SH_ID)
write_faa(hit_sh$SH_ID, hit_sh$seq, hit_faa)
write_faa(uniprot$UniProt, uniprot$seq, up_faa)

# Same protein = >= 95 % identity over >= 90 % of both sequences
sh_map <- blastp(hit_faa, up_faa, 5) %>%
  filter(pident >= 95, length / qlen >= 0.9, length / slen >= 0.9) %>%
  group_by(qseqid) %>% filter(bitscore == max(bitscore)) %>%
  left_join(uniprot %>% select(UniProt, BV98), by = c("sseqid" = "UniProt")) %>%
  summarise(UniProt = str_c(sseqid, collapse = "; "),
            BV98    = str_c(unique(na.omit(BV98)), collapse = "; ")) %>%
  rename(SH_ID = qseqid)

### 4. Output: one table, enzymes without hits included ----
final <- ref %>%
  select(ref_ID, Gene, Function, Pathway, Organism, Reference) %>%
  left_join(hits, by = "ref_ID") %>%
  left_join(sh %>% select(SH_ID, SH_annotation), by = "SH_ID") %>%
  left_join(sh_map, by = "SH_ID") %>%
  arrange(ref_ID, desc(bitscore)) %>%
  select(ref_ID, Gene, Function, Pathway, Organism, Reference,
         SH_ID, BV98, UniProt, SH_annotation,
         seq_identity, ref_cov, SH_cov, evalue, bitscore, reciprocal_best_hit)

write_csv(final, file.path(out_path, "Sh_vs_steroid_enzymes.csv"), na = "")

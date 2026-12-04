//  hla-mapper
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br


#ifndef external_h
#define external_h

#include <iostream>
#include <cstdio>
#include <map>
#include <unordered_map>

using namespace std;

extern string ostype;
extern int screen_size;
extern int v_debug;
extern int v_quiet;
extern string v_message;
extern vector<string> warnings;
extern int maxthreads;

extern string Program_name;
extern string Program_company;
extern string Program_version;
extern string Program_author;
extern string Program_date;
extern string Program_website;
extern string dbengine;


extern map <string,int> samtools_versions;
extern map <string,int> bwa_versions;
extern map <string,int> whats_versions;
extern map <string,int> hapcut_versions;
extern map <string,int> freebayes_versions;
extern map <string,int> bcf_versions;
extern map <string,int> minimap_versions;
extern map <string,int> star_versions;
extern map <string,int> abra_versions;

extern unsigned long v_memory;
extern string v_threads;
extern string v_output;
extern string v_db;
extern string v_r0;
extern string v_r1;
extern string v_r2;
extern string v_hg38_reference;
extern string v_bam;
extern string v_sample;
extern string v_pattern;
extern string v_map_type;

extern int v_callint;
extern string v_command;
extern string v_system_out;
extern string v_regions;

extern string v_bwa;
extern string v_samtools;
extern string v_freebayes;
extern string v_gatk;
extern string v_abra;
extern string v_bcftools;
extern string v_whats;
extern string v_minimap;
extern string v_star;
extern string v_hapcut;
extern string v_extracthairs;

extern int v_nanopore;
extern int v_customize;
extern int v_rna;
extern int v_exome;
extern int v_rnaseq;
extern int v_verbose;
extern int v_skip_unmapped;
extern int v_do_plots;
extern int usechr;
extern int v_skiptyping;
extern int v_mhc;
extern int v_chr6;
extern int v_full;
extern int v_exons;
extern int v_cds;
extern int v_intron;
extern int v_call_genotype;
extern int v_phase;
extern int v_continue;
extern int v_join;
extern int v_alpha;
extern float v_beta;
extern float v_gamma;
extern float v_delta;
extern int v_lowcov;
extern int v_indel_realign;
extern string v_vcf;
extern int v_secondary;
extern int v_maxsamples;
extern int v_overlap;
extern int v_mindepth;
extern float v_depthprop;
extern int v_help;
extern int v_use_gatk;
extern int v_gvcf;
extern int v_edgetrim;
extern int v_clair;

extern int v_size;
extern int downsampling;
extern int v_alleles;
extern int v_buffer;
extern double v_tolerance;
extern double v_mtrim_error;
extern int motif_size;
extern string v_genes;
extern std::map <string,int> position_hg38;
extern std::map <string,string> chr_hg38;
extern std::map <string,string> chr_size_hg38;
extern std::map <string,int> gene_opt_start;
extern std::map <string,int> gene_opt_end;
extern map <string,string> gene_adj;
extern string v_bed;
extern double read_mean_size;
extern string v_sample_list;
extern string v_reference_name;
extern string v_target;
extern int v_update_call;
extern int v_split;
extern int v_timeout;
extern string freebayes_parameters;
extern string v_clair_model;

extern map <string, int> sequence_size_r1;
extern map <string, int> sequence_size_r2;
extern map <pair<string,string>, int> sequence_list_r1;
extern map <pair<string,string>, int> sequence_list_r2;
extern map <pair<string,string>, int> sequence_address;

extern vector<string> v_gene_list;
extern string v_custom_path;
extern string v_alignment;

#endif /* external_h */

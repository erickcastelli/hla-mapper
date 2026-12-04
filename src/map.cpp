//  hla-mapper 5
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br
// Contributions from code on the web


#include <iostream>
#include <stdlib.h>
#include <stdio.h>
#include <cstdlib>
#include <fstream>
#include <vector>
#include <map>
#include <boost/algorithm/string.hpp>
#include <string>
#include <thread>
#include <unordered_map>
#include <cstring>
#include <cassert>
#include <future>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <mutex>

#include <sstream>
#include <algorithm>
#include <cctype>

#include "external.hpp"
#include "functions.hpp"
#include "ThreadPool.hpp"
#include "preselect.hpp"
#include "genotype.hpp"



vector <string> selected_results_r1;
vector <string> selected_results_r2;
vector <string> selected_results_trim_r1;
vector <string> selected_results_trim_r2;

// for Nanopore
map <pair<string,string>,int> long_score;
map <string,int> long_size;
map <string,int> long_subreads;
int long_minreadsize = 200;
string original_output;


mutex mtx_map;



class ProcessedSAMLine {
public:
    class FlagInfo {
    public:
        int flag;
        bool isPrimary;
    };

    class ReadID {
    public:
        std::string id;
    };

    class Sequence {
    public:
        std::string seq;
    };

    class Quality {
    public:
        std::string qual;
    };

    class BaseMods {
    public:
        std::string mmTag;
        std::string mlTag;
    };

    class NMTag {
    public:
        int nm;
    };

    class SeqSize {
    public:
        int size;
    };

    FlagInfo flagInfo;
    ReadID readID;
    Sequence sequence;
    Quality quality;
    BaseMods baseMods;
    NMTag nmTag;
    SeqSize seqSize;
    
    bool valid; 
    ProcessedSAMLine() : valid(false) {}
};

char getComplement(char c) {
    switch (c) {
        case 'A': return 'T'; case 'a': return 't';
        case 'C': return 'G'; case 'c': return 'g';
        case 'G': return 'C'; case 'g': return 'c';
        case 'T': return 'A'; case 't': return 'a';
        case 'N': return 'N'; case 'n': return 'n';
        default: return c;
    }
}

std::string reverseComplement(const std::string& seq) {
    std::string rev;
    rev.reserve(seq.length());
    for (auto it = seq.rbegin(); it != seq.rend(); ++it) {
        rev += getComplement(*it);
    }
    return rev;
}


ProcessedSAMLine processAlignment(const std::string& samLine) {
    ProcessedSAMLine result;
    result.valid = false;

    std::istringstream iss(samLine);
    std::string qname, flag_str, rname, pos_str, mapq_str, cigar, rnext, pnext, tlen, seq, qual;

    if (!(iss >> qname >> flag_str >> rname >> pos_str >> mapq_str >> cigar >> rnext >> pnext >> tlen >> seq >> qual)) {
        return result; 
    }

    int flag = std::stoi(flag_str);

    result.flagInfo.flag = flag;
    bool isSecondary = (flag & 256) != 0;
    bool isSupplementary = (flag & 2048) != 0;
    bool isUnmapped = (flag & 4) != 0;

    if (isSecondary || isSupplementary || isUnmapped) {
        result.flagInfo.isPrimary = false;
        return result;
    }
    result.flagInfo.isPrimary = true;
    result.readID.id = qname;

    int clip_start = 0;
    int clip_end = 0;
    std::vector<std::pair<int, char>> cigar_ops;
    int num = 0;
    for (char c : cigar) {
        if (isdigit(c)) {
            num = num * 10 + (c - '0');
        } else {
            cigar_ops.push_back({num, c});
            num = 0;
        }
    }

    int start_idx = 0;
    if (!cigar_ops.empty() && cigar_ops[start_idx].second == 'H') start_idx++;
    if (start_idx < cigar_ops.size() && cigar_ops[start_idx].second == 'S') {
        clip_start = cigar_ops[start_idx].first;
    }

    int end_idx = (int)cigar_ops.size() - 1;
    if (end_idx >= 0 && cigar_ops[end_idx].second == 'H') end_idx--;
    if (end_idx >= 0 && cigar_ops[end_idx].second == 'S') {
        clip_end = cigar_ops[end_idx].first;
    }

    if (clip_start + clip_end > (int)seq.length()) {
        clip_start = 0; 
        clip_end = 0;
    }

    bool is_rev = (flag & 16) != 0;

    std::string full_orig_seq = is_rev ? reverseComplement(seq) : seq;
    std::string full_orig_qual = qual;
    if (is_rev) {
        std::reverse(full_orig_qual.begin(), full_orig_qual.end());
    }

    int clip_left = is_rev ? clip_end : clip_start;
    int kept_len = (int)seq.length() - clip_start - clip_end;

    if (kept_len <= 0) {
        return result;
    }

    std::string trimmed_orig_seq = full_orig_seq.substr(clip_left, kept_len);
    std::string trimmed_orig_qual = full_orig_qual.substr(clip_left, kept_len);

    result.sequence.seq = trimmed_orig_seq;
    result.quality.qual = trimmed_orig_qual;
    result.seqSize.size = trimmed_orig_seq.length();

    std::string rest;
    std::string mm_str = "";
    std::string ml_str = "";
    int nm_val = 0;

    while (iss >> rest) {
        if (rest.size() > 5 && rest.substr(0, 5) == "MM:Z:") {
            mm_str = rest.substr(5);
        } else if (rest.size() > 5 && rest.substr(0, 5) == "ML:B:") {
            ml_str = rest.substr(5);
        } else if (rest.size() > 5 && rest.substr(0, 5) == "NM:i:") {
            nm_val = std::stoi(rest.substr(5));
        }
    }

    result.nmTag.nm = nm_val;

    std::vector<int> ml_values;
    if (!ml_str.empty() && ml_str.size() > 2) {
        std::stringstream mls(ml_str.substr(2)); // Skip "C,"
        std::string val;
        while (std::getline(mls, val, ',')) {
            ml_values.push_back(std::stoi(val));
        }
    }

    struct ModInfo {
        char target;
        char strand;
        std::string mods;
        std::vector<int> skips;
        std::vector<int> mls;
    };

    std::vector<ModInfo> parsed_mods;
    int global_ml_idx = 0;

    std::stringstream mms(mm_str);
    std::string mod_token;
    while (std::getline(mms, mod_token, ';')) {
        if (mod_token.empty()) continue;
        ModInfo m;
        m.target = mod_token[0];
        m.strand = mod_token[1];
        size_t comma_idx = mod_token.find(',');
        if (comma_idx == std::string::npos) {
            m.mods = mod_token.substr(2);
        } else {
            m.mods = mod_token.substr(2, comma_idx - 2);
            std::stringstream skips_ss(mod_token.substr(comma_idx + 1));
            std::string skip_val;
            while (std::getline(skips_ss, skip_val, ',')) {
                m.skips.push_back(std::stoi(skip_val));
                if (global_ml_idx < ml_values.size()) {
                    m.mls.push_back(ml_values[global_ml_idx++]);
                }
            }
        }
        parsed_mods.push_back(m);
    }

    std::string new_mm_str = "";
    std::vector<int> final_ml_vals;

    for (auto& m : parsed_mods) {
        std::vector<int> abs_indices_orig;
        int skip_idx = 0;
        int current_skip = m.skips.empty() ? -1 : m.skips[0];
        
        for (int i = 0; i < (int)full_orig_seq.length(); ++i) {
            if (full_orig_seq[i] == m.target) {
                if (current_skip == 0) {
                    abs_indices_orig.push_back(i);
                    skip_idx++;
                    if (skip_idx < (int)m.skips.size()) {
                        current_skip = m.skips[skip_idx];
                    } else {
                        current_skip = -1;
                    }
                } else if (current_skip > 0) {
                    current_skip--;
                }
            }
        }

        std::vector<int> kept_indices;
        std::vector<int> kept_mls;
        for (size_t i = 0; i < abs_indices_orig.size(); ++i) {
            int pos = abs_indices_orig[i];
            if (pos >= clip_left && pos < clip_left + kept_len) {
                int new_pos = pos - clip_left;
                kept_indices.push_back(new_pos);
                if (i < m.mls.size()) {
                    kept_mls.push_back(m.mls[i]);
                }
            }
        }

        std::vector<int> new_skips;
        int current_new_skip = 0;
        int mod_idx = 0;
        for (int i = 0; i < (int)trimmed_orig_seq.length(); ++i) {
            if (trimmed_orig_seq[i] == m.target) {
                if (mod_idx < (int)kept_indices.size() && i == kept_indices[mod_idx]) {
                    new_skips.push_back(current_new_skip);
                    current_new_skip = 0;
                    mod_idx++;
                } else {
                    current_new_skip++;
                }
            }
        }

        if (!new_skips.empty() || m.skips.empty()) {
            new_mm_str += std::string(1, m.target) + m.strand + m.mods;
            for (int sk : new_skips) {
                new_mm_str += "," + std::to_string(sk);
            }
            new_mm_str += ";";
            
            for (int ml : kept_mls) {
                final_ml_vals.push_back(ml);
            }
        }
    }

    result.baseMods.mmTag = new_mm_str.empty() ? "" : "MM:Z:" + new_mm_str;
    
    if (!final_ml_vals.empty()) {
        std::string new_ml_str = "ML:B:C";
        for (int ml : final_ml_vals) {
            new_ml_str += "," + std::to_string(ml);
        }
        result.baseMods.mlTag = new_ml_str;
    } else {
        result.baseMods.mlTag = "";
    }

    result.valid = true;
    return result;
}











void read_sam_dna (int frame, string sam, string gene)
{
    ifstream input( sam.c_str() );
    for( std::string line; getline( input, line ); )
    {
        if (line.substr(0,1) == "@") {continue;}
        vector<string> sam_line;
        boost::split(sam_line,line,boost::is_any_of("\t"));
  
        int mm = 10000;
        if ((sam_line[2] == "*") || (sam_line[5] == "*")) {continue;}

        if (sam_line[11].substr(0,2) != "NM") {continue;}
		vector<string> nm_value;
        boost::split(nm_value,sam_line[11],boost::is_any_of(":"));
        mm = stoi(nm_value[2]);
        

        string cigar = splitcigar(sam_line[5]);
        vector<string> cigardata;
        boost::split(cigardata,cigar,boost::is_any_of(","));
        string c1 = cigardata[0];
        string c2 = cigardata[cigardata.size()-1];
        
        if ((c1 != "") && (mm != 10000))
        {
            if ((c1.substr(c1.size()-1,1) == "S") || (c1.substr(c1.size()-1,1) == "H"))
            {mm = mm + stoi(c1.substr(0,c1.size()));}
        }
        if ((c2 != "") && (mm != 10000))
        {
            if ((c2.substr(c2.size()-1,1) == "S") || (c2.substr(c2.size()-1,1) == "H"))
            {mm = mm + stoi(c2.substr(0,c2.size()));}
        }
        
        if ((sam_line[0].substr(sam_line[0].size()-2,2) == "/1") || (sam_line[0].substr(sam_line[0].size()-2,2) == "/2")){sam_line[0] = sam_line[0].substr(0,sam_line[0].size()-2);}

        
        pair <string,string> key = make_pair(gene,sam_line[0]);
        
        if (frame == 1) {
            if (sequence_list_r1.find(key) != sequence_list_r1.end())
            {
                if (sequence_list_r1[key] > mm + 1)
                {
					sequence_list_r1[key] = mm + 1;
                }
            }
            else {
				sequence_list_r1[key] = mm + 1;
            }
        }
        
        if (frame == 2) {
            if (sequence_list_r2.find(key) != sequence_list_r2.end())
            {
				if (sequence_list_r2[key] > mm +1)
                {
					sequence_list_r2[key] = mm +1;
                }
            }
            else {
				sequence_list_r2[key] = mm +1;
            }
        }
    }
    input.close();
    removefile(sam,v_debug);
}



void main_map ()
{
    int v_check = 0;
	if (v_db == "") {v_check = 0;}
    if ((v_r0 != "") && (v_db != "")){v_check = 1;}
    if (((v_r1 != "") && (v_r2 != "")) && (v_db != "")) {v_check = 1;}
    if ((v_bam != "") && (v_db != "")) {v_check = 1;}
	
	original_output = v_output;

	if ((v_r1 != "") && (v_sample == "")) 
	{
		string basefile = v_r1;
		string basename = basefile.substr(basefile.find_last_of("/\\") + 1);
		v_sample = basename; 
		boost::algorithm::replace_all(v_sample, ".fastq.gz", "");
		boost::algorithm::replace_all(v_sample, ".fastq", "");
		boost::algorithm::replace_all(v_sample, ".fq.gz", "");
		boost::algorithm::replace_all(v_sample, ".fq", "");
		if (v_pattern != "") {boost::algorithm::replace_all(v_sample, v_pattern, "");}
		v_sample = v_sample + "_";
	}

	if ((v_r0 != "") && (v_sample == "")) 
	{
		string basefile = v_r0;
		string basename = basefile.substr(basefile.find_last_of("/\\") + 1);
		v_sample = basename; 
		boost::algorithm::replace_all(v_sample, ".fastq.gz", "");
		boost::algorithm::replace_all(v_sample, ".fastq", "");
		boost::algorithm::replace_all(v_sample, ".fq.gz", "");
		boost::algorithm::replace_all(v_sample, ".fq", "");
		if (v_pattern != "") {boost::algorithm::replace_all(v_sample, v_pattern, "");}
		v_sample = v_sample + "_";
	}


	if ((v_bam != "") && (v_sample == "")) 
	{
		string basefile = v_bam;
		string basename = basefile.substr(basefile.find_last_of("/\\") + 1);
		v_sample = basename;
		boost::algorithm::replace_all(v_sample, ".bam", "");
		boost::algorithm::replace_all(v_sample, ".BAM", "");
		if (v_pattern != "") {boost::algorithm::replace_all(v_sample, v_pattern, "");}
		v_sample = v_sample + "_";
	}
	
	if (v_sample == "") {v_check = 0;}
	

  
    if (v_check == 0)
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Program:   " + Program_name + "::map";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Version:   " + Program_version + ", " + Program_date;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
  
  
        help_message (screen_size, 0,   "Goal:      Map sequencing reads to HLA gene references for downstream", 1, v_quiet);
        help_message (screen_size, 0,   "           genotyping analysis. Extracts HLA-relevant reads and optimizes", 1, v_quiet);
        help_message (screen_size, 0,   "           alignments using comprehensive allele databases.", 1, v_quiet);
        help_message (screen_size, 0,   "", 1, v_quiet);
        
        v_message = "Usage:     hla-mapper map -r1 R1.gz -r2 R2.gz -sample sample_name <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "           hla-mapper map -bam your.bam -sample sample_name <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "           hla-mapper map -r0 single.fq -sample sample_name <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "           hla-mapper map --help";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        
        screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "Input options (bam, r1 and r2, or r0):", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-bam [STRING]   BAM file", 1, v_quiet);
        help_message (screen_size, 2,   "                BAM file with reads aligned using BWA MEM or", 1, v_quiet);
        help_message (screen_size, 2,   "                minimap2 against hg38 reference genome", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-r1  [STRING]   Paired-end forward fastq (supports .fq, .fastq, .gz)", 1, v_quiet);
        help_message (screen_size, 2,   "                Forward fastq file from paired-end sequencing data.", 1, v_quiet);
        help_message (screen_size, 2,   "                Requires -r2 to be specified.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-r2  [STRING]   Paired-end reverse fastq (supports .fq, .fastq, .gz)", 1, v_quiet);
        help_message (screen_size, 2,   "                Reverse fastq file from a paired-end sequencing data.", 1, v_quiet);
        help_message (screen_size, 2,   "                Requires -r1 to be specified.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-r0  [STRING]   Single-end fastq (supports .fq, .fastq, .gz)", 1, v_quiet);
        help_message (screen_size, 2,   "                Fastq file from single-end sequencing data.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

       screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "General options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-sample    [STRING]   Sample name [default: derived from input filename]", 1, v_quiet);
        help_message (screen_size, 2,   "                      Sample identifier used in output files. If not", 1, v_quiet);
        help_message (screen_size, 2,   "                       specified, hla-mapper derives it from input filename.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-hg38      [STRING]   hg38 reference FASTA, indexed with BWA", 1, v_quiet);
        help_message (screen_size, 2,   "                      When the input is r1/r2 or r0 and the hg38 reference", 1, v_quiet);
        help_message (screen_size, 2,   "                      is provided, hla-mapper will first align the reads", 1, v_quiet);
        help_message (screen_size, 2,   "                      to this reference, then process the resulting BAM.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-pattern   [STRING]   Pattern to remove from auto sample name", 1, v_quiet);
        help_message (screen_size, 2,   "                      Text pattern excluded from automatically assigned", 1, v_quiet);
        help_message (screen_size, 2,   "                      sample names. Useful for batch processing.", 1, v_quiet);
        help_message (screen_size, 2,   "                      E.g., -bam HG01.chr.bam -pattern .chr. sample->HG01", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-output    [STRING]   Output directory [default: input directory]", 1, v_quiet);
        help_message (screen_size, 2,   "                      Directory for output files. For batch processing,", 1, v_quiet);
        help_message (screen_size, 2,   "                      multiple samples, use the same output directory.", 1, v_quiet);
        help_message (screen_size, 2,   "                      If not specified, creates 'hla-mapper' subdirectory ", 1, v_quiet);
        help_message (screen_size, 2,   "                      next to input file.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-threads   [INTEGER]  Number of processing threads [default: " + v_threads + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                      hla-mapper auto-detects available CPU cores and,", 1, v_quiet);
        help_message (screen_size, 2,   "                      assigns half (maximum " + to_string(maxthreads) + " threads per run).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-error     [FLOAT]    Quality threshold for base trimming [default: " + to_string(v_mtrim_error).substr(0,4) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                      hla-mapper identifies the longest sequence stretch", 1, v_quiet);
        help_message (screen_size, 2,   "                      where all bases have P-values higher", 1, v_quiet);
        help_message (screen_size, 2,   "                      than (1 - error) for quality-based trimming.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 
 
 
        screen_message (screen_size, 2, "-tolerance [FLOAT]    Mismatch tolerance [default: 0.05 Illumina, 0.1 ONT]", 1, v_quiet);
        help_message (screen_size, 2,   "                      Maximum proportion of mismatches allowed between", 1, v_quiet);
        help_message (screen_size, 2,   "                      a read and known alleles of a particular locus.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);




  	    screen_message (screen_size, 2, "", 1, v_quiet);
        
        screen_message (screen_size, 2, "--skip_unmapped       Skip unmapped reads (not recommended)", 1, v_quiet);
        help_message (screen_size, 2,   "                      Excludes unmapped reads from BAM processing.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Faster execution but not recommended, as", 1, v_quiet);
        help_message (screen_size, 2,   "                      some valid HLA reads may be among unmapped reads.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 
        screen_message (screen_size, 2, "--adjustment          Perform alignment adjustment by using pseudo-typing", 1, v_quiet);
        help_message (screen_size, 2,   "                      The adjustment algorithm selects the best-matching", 1, v_quiet);
        help_message (screen_size, 2,   "                      known alleles and optimizes alignments accordingly.", 1, v_quiet);
        help_message (screen_size, 2,   "                      It is time-consuming, but it might improve read depth", 1, v_quiet);
        help_message (screen_size, 2,   "                      in some regions. Little to no impact on allele calling.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--skip_indel_realign  Skip realignment of large InDels (not recommended)", 1, v_quiet);
        help_message (screen_size, 2,   "                      Disables ABRA2-based InDel realignment, which", 1, v_quiet);
        help_message (screen_size, 2,   "                      improves accuracy for SNP and allele calling.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Faster execution but reduced variant calling accuracy.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 

        screen_message (screen_size, 2, "--mhc                 Include entire MHC region in new alignments", 1, v_quiet);
        help_message (screen_size, 2,   "                      When input BAM contains reads across the entire", 1, v_quiet);
        help_message (screen_size, 2,   "                      MHC region, output BAM will preserve these reads.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Default: only HLA gene-aligned reads.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--chr6                Include full chromosome 6 in new alignments", 1, v_quiet);
        help_message (screen_size, 2,   "                      When input BAM contains reads across the entire", 1, v_quiet);
        help_message (screen_size, 2,   "                      chromosome 6 region, the output BAM will preserve", 1, v_quiet);
        help_message (screen_size, 2,   "                      these reads. Default: only HLA gene-aligned reads.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--full                Include entire BAM in new alignments", 1, v_quiet);
        help_message (screen_size, 2,   "                      When the input is whole-genome BAM file,", 1, v_quiet);
        help_message (screen_size, 2,   "                      output BAM will contain all original data.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Default: only HLA-gene aligned reads.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--genotype            Automatically run genotype analysis after mapping", 1, v_quiet);
        help_message (screen_size, 2,   "                      Executes genotype function immediately after alignment.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Not recommended for multi-sample processing.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--quiet               Suppress verbose output", 1, v_quiet);
        help_message (screen_size, 2,   "                      Disables progress messages and verbose logging.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

       screen_message (screen_size, 2, "--help                Detailed description of each option and flag", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 
        screen_message (screen_size, 2, "", 1, v_quiet);
        screen_message (screen_size, 0, "Sequencing platform (choose ONE if not Illumina WGS):", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--illumina            Illumina short-read data [DEFAULT]", 1, v_quiet);
        help_message (screen_size, 2,   "                      For Illumina whole-genome or amplicon sequencing data", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--ion                 Ion Torrent short-read data (not tested)", 1, v_quiet);
        help_message (screen_size, 2,   "                      For Ion Torrent amplicon data. Not recommended for HLA", 1, v_quiet);
        help_message (screen_size, 2,   "                      typing due to platform-specific error patterns.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--exome               Exomes (WES, WXS) data", 1, v_quiet);
        help_message (screen_size, 2,   "                      For Illumina Exomes (whole and panels).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--nanopore            Oxford Nanopore R10.4.1+ data (requires -bam)", 1, v_quiet);
        help_message (screen_size, 2,   "                      For Oxford Nanopore (ONT) R10.4.1+ long-read data.", 1, v_quiet);
        help_message (screen_size, 2,   "                      R9.4.1 and earlier chemistry versions not supported.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "", 1, v_quiet);
        return;
    }

	

	map <string,string> subscoring;
	subscoring["HLA-A"] = "HLA-H,others";
	subscoring["HLA-B"] = "HLA-C,others";
	subscoring["HLA-C"] = "HLA-B,others";
	subscoring["HLA-G"] = "HLA-A,others";
	subscoring["HLA-E"] = "others";
	subscoring["HLA-F"] = "others";
	subscoring["HLA-H"] = "HLA-A,others";
	subscoring["MICA"] = "MICB,others";
	subscoring["MICB"] = "MICA,others";
	subscoring["HLA-DRA"] = "others";
	subscoring["HLA-DOA"] = "HLA-DOB,others";
	subscoring["HLA-DOB"] = "HLA-DOA,others";
	subscoring["HLA-DM"] = "others";
	subscoring["TAP"] = "others";
	subscoring["TNF"] = "others";
	subscoring["HLA-DRB1"] = "HLA-DRB3,HLA-DRB4,HLA-DRB5,HLA-DQB1,HLA-DQB2,others";
	subscoring["HLA-DRB3"] = "HLA-DRB1,HLA-DRB4,HLA-DRB5,HLA-DQB1,HLA-DQB2,others";
	subscoring["HLA-DRB4"] = "HLA-DRB3,HLA-DRB1,HLA-DRB5,HLA-DQB1,HLA-DQB2,others";
	subscoring["HLA-DRB5"] = "HLA-DRB3,HLA-DRB4,HLA-DRB1,HLA-DQB1,HLA-DQB2,others";
	subscoring["HLA-DQA1"] = "HLA-DQA2,HLA-DPAB1,others";
	subscoring["HLA-DQB1"] = "HLA-DRB1,HLA-DRB3,HLA-DRB4,HLA-DRB5,HLA-DQB2,HLA-DPB2,HLA-DPAB1,others";
	subscoring["HLA-DQA2"] = "HLA-DQA1,HLA-DPAB1,others";
	subscoring["HLA-DQB2"] = "HLA-DRB1,HLA-DRB3,HLA-DRB4,HLA-DRB5,HLA-DQB1,HLA-DPB2,HLA-DPAB1,others";
	subscoring["HLA-DPB2"] = "HLA-DPAB1,others";
	subscoring["HLA-DPAB1"] = "HLA-DQB1,HLA-DQB2,HLA-DPB2,others";



    debug_message("Checking style and hg38...");
	if (((v_nanopore == 1) && (v_bam == "")) && (v_hg38_reference == "")){
        if (v_bam == "")
		{
			v_r1 = "";
			v_r0 = "";
			v_r2 = "";
			warnings.push_back("You must use -bam or both -r0 and -hg38 for nanopore data");
			main_map();
			return;
		}
	}

 	if (((v_nanopore == 1) && (v_r0 != "")) && (v_hg38_reference == "")){
        if (v_bam == "")
		{
			v_r1 = "";
			v_r0 = "";
			v_r2 = "";
			warnings.push_back("You must use -bam or both -r0 and -hg38 for nanopore data");
			main_map();
			return;
		}
	} 
	

    debug_message("Checking that R1 and R2 must be different ...");	
    if (((v_bam == "") && (v_r1 == v_r2)) && (v_r0 == ""))
    {
        warnings.push_back("r1 and r2 must be different fastq files.");
		v_r1 = "";
		v_r2 = "";
		v_r0 = "";
		v_bam = "";
        main_map();
        return;
    }


    debug_message("Checking BAM file ...");	
    if (v_bam != "") {
        
		string file = v_bam;
		boost::to_upper(file);
		if (! ends_with(file,".BAM")) 
		{
			warnings.push_back ("This is not a BAM file."); 
            v_sample = "";
            v_r1 = "";
            v_r0 = "";
            v_r2 = "";
            v_bam = "";
            main_map();
			return;
		}
		
		
		ifstream file_bam(v_bam.c_str());
        if (!file_bam)
        {
            warnings.push_back ("This BAM file is not accessible.");
            v_sample = "";
            v_r1 = "";
            v_r0 = "";
            v_r2 = "";
            v_bam = "";
            main_map();
            return;
        }
        file_bam.close();
    }


    debug_message("Checking R1 file ...");	
    if (v_r1 != "") {
		
		
		string file = v_r1;
		boost::to_upper(file);
		if (((ends_with(file,".FQ"))  || (ends_with(file,".FQ.GZ"))) || ((ends_with(file,".FASTQ"))  || (ends_with(file,".FASTQ.GZ"))))
		{}
		else {
			warnings.push_back ("This is not a FASTQ file."); 
            v_sample = "";
            v_r1 = "";
            v_r0 = "";
            v_r2 = "";
            v_bam = "";
            main_map();
			return;
		}
		
        ifstream file_r1(v_r1.c_str());
        if (!file_r1)
        {
            warnings.push_back ("This FASTQ file is not accessible.");
            v_sample = "";
            v_r1 = "";
            v_r0 = "";
            main_map();
            return;
        }
        file_r1.close();
    }

    debug_message("Checking R0 file ...");	

    if (v_r0 != "") {
		
		string file = v_r0;
		boost::to_upper(file);
		if (((ends_with(file,".FQ"))  || (ends_with(file,".FQ.GZ"))) || ((ends_with(file,".FASTQ"))  || (ends_with(file,".FASTQ.GZ"))))
		{}
		else {
			warnings.push_back ("This is not a FASTQ file."); 
            v_sample = "";
            v_r1 = "";
            v_r0 = "";
            v_r2 = "";
            v_bam = "";
            main_map();
			return;
		}
		
        ifstream file_r1(v_r0.c_str());
        if (!file_r1)
        {
            warnings.push_back ("This FASTQ file is not accessible.");
            v_sample = "";
            v_r1 = "";
            v_r0 = "";
            main_map();
            return;
        }
        file_r1.close();
    }
    
    debug_message("Checking R2 file ...");	
  
    if (v_r2 != "") {
        
		string file = v_r2;
		boost::to_upper(file);
		if (((ends_with(file,".FQ"))  || (ends_with(file,".FQ.GZ"))) || ((ends_with(file,".FASTQ"))  || (ends_with(file,".FASTQ.GZ"))))
		{}
		else {
			warnings.push_back ("This is not a FASTQ file."); 
            v_sample = "";
            v_r1 = "";
            v_r0 = "";
            v_r2 = "";
            v_bam = "";
            main_map();
			return;
		}
		
		ifstream file_r2(v_r2.c_str());
        if (!file_r2)
        {
            warnings.push_back ("This FASTQ file is not accessible..");
            v_sample = "";
            v_r2 = "";
            main_map();
            return;
        }
        file_r2.close();
    }
    
     debug_message("Checking FQ and GZ ...");	
   
    if (((ends_with(v_r1,".fq")) && (ends_with(v_r2,".gz"))) || ((ends_with(v_r2,".fq")) && (ends_with(v_r1,".gz"))))
    {
        
        warnings.push_back ("hla-mapper cannot deal with .fastq and .gz files simultaneously.");
        v_sample = "";
        v_r1 = "";
        main_map();
        return;
    }
    
    if (((ends_with(v_r1,".fastq")) && (ends_with(v_r2,".gz"))) || ((ends_with(v_r2,".fastq")) && (ends_with(v_r1,".gz"))))
    {
        warnings.push_back ("hla-mapper cannot deal with .fastq and .gz files simultaneously.");
        v_sample = "";
        v_r1 = "";
        main_map();
        return;
    }
    
    if (((v_r1 != "") && (v_r2 == "")) || ((v_r1 == "") && (v_r2 != "")))
    {
        warnings.push_back ("You must indicate both r1 and r2 when in paired-end mode.");
        v_sample = "";
        v_r1 = "";
        main_map();
        return;
    }
	

   
    // checking database
	debug_message("Checking database presence - start");
    string v_db_info = "";
    if (v_rna == 1) {v_db_info = v_db + "/db_rna.info";}
    if (v_rna == 0) {v_db_info = v_db + "/db_dna.info";}
	
    boost::replace_all(v_db_info, "\\ ", " ");

    if (! fileExists(v_db_info))
    {
        v_message = "Error accessing database " + v_db_info;
        cout << v_message << endl;
        warnings.push_back (v_message);
        v_r0 = "";
        v_r1 = "";
        v_bam = "";
        main_map();
        return;
    }
	debug_message("Checking database presence - end");



	debug_message("Reading database - start");
    ifstream file_db(v_db_info.c_str());
    int db_version_ok = 0;
	map <string,string> list_of_chrs;
    for( std::string line; getline( file_db, line ); )
    {
        if (line == dbengine) {
            db_version_ok = 1;
            continue;
        }
        vector<string> db_data;
        boost::split(db_data,line,boost::is_any_of(","));
        if (db_data[0] == "GENE")
        {
            if (db_data.size() < 3) {warnings.push_back("There is something wrong with this hla-mapper database."); db_version_ok = 0; continue;}
			v_genes = v_genes + db_data[1] + ",";

			vector <string> sub;
			boost::split(sub,db_data[2],boost::is_any_of(":"));
            chr_hg38[db_data[1]] = sub[0];
			list_of_chrs[sub[0]] = db_data[4];
			string positions = sub[1];
			boost::split(sub,positions,boost::is_any_of("-"));
            gene_opt_start[db_data[1]] = stoi(sub[0]);
            gene_opt_end[db_data[1]] = stoi(sub[1]);
            chr_size_hg38[db_data[1]] = db_data[4];
            gene_adj[db_data[1]] = db_data[5];
        }

    }
    file_db.close();
    
    debug_message("Reading database - end");

	if (chr_hg38.size() == 0) {
		warnings.push_back("There is something wrong with this hla-mapper database.");
		return;
	}

    if (db_version_ok == 0) {
        v_message = "This database is not compatible with this version of hla-mapper.";
        warnings.push_back (v_message);
        v_r1 = "";
		v_bam = "";
        return;
    }
    


    if (v_bam != "")
    {
        if (v_bed != "")
        {
            ifstream file_bed(v_bed.c_str());
            if (!file_bed)
            {
                warnings.push_back ("There is something wrong with this hla-mapper database.");
                v_sample = "";
                v_r1 = "";
                v_bam = "";
                v_r2 = "";
                main_map();
                return;
            }
            file_bed.close();
        }
    }
    

    
    v_callint = 1;
    string v_sample_sub = v_sample.substr(0, v_sample.size()-1);
  
    // criando output folder
	debug_message("Creating output structure - start");
    if (v_output == "")
    {
        if (v_bam != "") {v_output = findfilepath(v_bam) + "/hla-mapper/";}
        if (v_r0 != "") {v_output = findfilepath(v_r0) + "/hla-mapper/";}
        if (v_r1 != "") {v_output = findfilepath(v_r1) + "/hla-mapper/";}
    }
    
    v_command = "mkdir " + v_output;
    v_system_out = GetStdoutFromCommand(v_command);
    v_command = "mkdir " + v_output + "/map/";
    v_system_out = GetStdoutFromCommand(v_command);
    v_command = "mkdir " + v_output + "/map/" + v_sample_sub;
    v_system_out = GetStdoutFromCommand(v_command);
    v_command = "mkdir " + v_output + "/map/" + v_sample_sub + "/log";
    v_system_out = GetStdoutFromCommand(v_command);
 
	if (v_rna == 1) {
		 v_command = "mkdir " + v_output + "/map/" + v_sample_sub + "/rnaseq_map/";
		v_system_out = GetStdoutFromCommand(v_command);
	}
	
    v_output = v_output + "/map/" + v_sample_sub + "/";
    
    
    if (! fileExists(v_output))
    {
        warnings.push_back ("Error creating the output folder.");
        v_sample = "";
        v_r1 = "";
        v_bam = "";
        v_r2 = "";
        main_map();
        return;
    }
    

    string v_general_log = v_output + v_sample_sub + ".hla-mapper.log";
    ofstream general_log;
    general_log.open (v_general_log.c_str());
    
    srand(time(NULL));

	debug_message("Creating output structure - end");




    
    screen_message (screen_size, 0, "", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = Program_name + "::map";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    general_log << v_message << endl;
 
    v_message = "Version " + Program_version;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    general_log << v_message << endl;
   

    v_message = "Number of threads: " + v_threads;
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = "Sample: " + v_sample_sub;
    screen_message (screen_size, 0, v_message, 1, v_quiet);

       
    if (v_exome == 1) {
        v_message = "Mode: only exons or exome";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
    }
    
	if (((v_exome == 0) && (v_rna == 0)) && (v_nanopore == 0)) {
        v_message = "Mode: full genome";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
    }
	
	
	if (v_nanopore == 1) {
        v_message = "Mode: Nanopore";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
		v_map_type = "single";
    }
	
    if (v_rna == 1) {
        v_message = "Mode: RNAseq";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
    }

    if ((v_mhc == 1) && (v_bam != "")) {
        v_message = "Output type: join new alignments with the entire MHC region";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
    }
	
	if (((v_mhc == 0) && (v_chr6 == 0)) && (v_full == 0)) {
        v_message = "Output type: HLA genes only";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
    }

	if ((v_chr6 == 1) && (v_bam != "")) {
        v_message = "Output type: join new alignments with chr6";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
    }
	
	if ((v_full == 1) && (v_bam != "")) {
        v_message = "Output type: join new alignments with the full BAM";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
    }
	

    // current date/time based on current system
    time_t now = time(0);
    // convert now to string form
    char* dt = ctime(&now);

	general_log << "Date: " << dt << endl;

    
    v_message = "Sample: " + v_sample_sub;
    general_log << v_message << endl;
    v_message = "Database: " + v_db;
    general_log << v_message << endl;
    v_message = "Output: " + v_output;
    general_log << v_message << endl;
    
    v_message = "Files (R0): " + v_r0;
    general_log << v_message << endl;
    v_message = "Files (R1): " + v_r1;
    general_log << v_message << endl;
    v_message = "Files (R2): " + v_r2;
    general_log << v_message << endl;
    v_message = "Files (BAM): " + v_bam;
    general_log << v_message << endl;


        
    v_message = "Trimming error: " + to_string(v_mtrim_error);
    general_log << v_message << endl;
    v_message = "Tolerance: " + to_string(v_tolerance);
    general_log << v_message << endl;
    v_message = "Minimum read size: " + to_string(v_size);
    general_log << v_message << endl;
 
    if (v_bam != "")
    {
        if (v_skip_unmapped == 1) {
            v_message = "Retrieving unmapped: no";
        }
        if (v_skip_unmapped == 0) {
            v_message = "Retrieving unmapped: yes";
        }
        general_log << v_message << endl;
    }


    if (v_skiptyping == 1) {
        v_message = "Performing adjustments: no";
    }
    if (v_skiptyping == 0) {
        v_message = "Performing adjustments: yes";
    }
    general_log << v_message << endl;
    

	if (((v_r1 != "") || (v_r0 != ""))	&& (v_hg38_reference != ""))
	{
		if ((! fileExists(v_hg38_reference + ".amb")) || (! fileExists(v_hg38_reference + ".ann")))
		{
			screen_message (screen_size, 0, "Maping reads to hg38 has failed ... genome is not indexed with BWA", 1, v_quiet);
			v_hg38_reference = "";
			v_bam = "";
		}
	}

	if (((v_r1 != "") || (v_r0 != ""))	&& (v_hg38_reference != ""))
	{
		
		screen_message (screen_size, 0, "Maping reads to hg38 ...", 2, v_quiet);
		
		string outbam = v_output + v_sample_sub + ".bam";
		string outlog = v_output + v_sample_sub + ".bam.log";
		
		if (v_nanopore == 0) {
			v_command = v_bwa + " mem -t " + v_threads + " -R \'@RG\\tID:" + v_sample_sub + "\\tSM:" + v_sample_sub + "\' " + v_hg38_reference;
			if (v_r0 != "") {v_command.append (" " + v_r0);}
			if (v_r1 != "") {v_command.append (" " + v_r1);}
			if (v_r2 != "") {v_command.append (" " + v_r2);}
		}
		if (v_nanopore == 1) {
			v_command = v_minimap + " -x map-ont -a -t " + v_threads + " -R \'@RG\\tID:" + v_sample_sub + "\\tSM:" + v_sample_sub + "\' " + v_hg38_reference;
			if (v_r0 != "") {v_command.append (" " + v_r0);}
			if (v_r1 != "") {v_command.append (" " + v_r1);}
			if (v_r2 != "") {v_command.append (" " + v_r2);}
		}
		

		int memmax = v_memory / stoi(v_threads);
		if (memmax < 1) {memmax = 1;}

		v_command.append (" 2> " + outlog + " | " + v_samtools + " sort -@ " + v_threads + " -m " + to_string(memmax) + "g -o " + outbam + " >> " + outlog);
		string outbwa = GetStdoutFromCommand(v_command);
		
		v_command = v_samtools + " index -@ " + v_threads + " " + outbam;
		outbwa = GetStdoutFromCommand(v_command);

		if (fileExists(outbam)) {
			v_bam = outbam;
			v_r0 = "";
			v_r1 = "";
			v_r2 = ""; 
			screen_message (screen_size, 0, "Maping reads to hg38 ... done", 1, v_quiet);
		}
		else {
			screen_message (screen_size, 0, "Maping reads to hg38 ... failed", 1, v_quiet);
			if (v_nanopore == 1) { 
				screen_message (screen_size, 0, "This is mandatory of Nanopore data. Quitting...", 1, v_quiet);
				return;
			}
		}


	}





  	debug_message("Preselection - start");  
    main_preselect();
  	debug_message("Preselection - end");  


    if (v_callint == 2) {return;}
   
    
    debug_message ("Sorting sequences ... loading ... start");
	screen_message (screen_size, 0, "Sorting sequences ...", 2, v_quiet);

	int loop = stoi(v_threads);
	boost::algorithm::erase_all(v_genes, " ");
	boost::split(v_gene_list,v_genes,boost::is_any_of(","));

	string selectcleanR1 = v_output + v_sample + "selected.trim.R1.fastq";
	string selectcleanR2 = v_output + v_sample + "selected.trim.R2.fastq";
	if (v_map_type == "single") {selectcleanR1 = v_output + v_sample + "selected.trim.R0.fastq";}
	
	if (v_nanopore == 1) {
		v_map_type == "single";
		selectcleanR1 = v_output + v_sample + "selected.R0.fastq";
	}
		
	selected_results_r1.clear();
	selected_results_r2.clear();
	selected_results_trim_r1.clear();
	selected_results_trim_r2.clear();
	
	map <string,int> r1_trim_id_map;
	unordered_map <string,string> r1_trim_seq_map;
	unordered_map <string,string> r2_trim_seq_map;
	unordered_map <string,string> r1_trim_qual_map;
	unordered_map <string,string> r2_trim_qual_map;

	ifstream r1sort (selectcleanR1.c_str());
	ifstream r2sort (selectcleanR2.c_str());
	
	double length_sum;
	double seqcount;
	
	for( std::string line; getline( r1sort, line ); )
	{
		string idr1 = line;
		getline( r1sort, line );
		string seqr1 = line;
		
		getline( r1sort, line );
		string infor1 = line;
		getline( r1sort, line );
		string qualr1 = line;

		getline( r2sort, line );
		string idr2 = line;
		getline( r2sort, line );
		string seqr2 = line;
		getline( r2sort, line );
		string infor2 = line;
		getline( r2sort, line );
		string qualr2 = line;

		r1_trim_id_map[idr1] = 1;
		r1_trim_seq_map[idr1] = seqr1;
		r2_trim_seq_map[idr1] = seqr2;
		r1_trim_qual_map[idr1] = qualr1;
		r2_trim_qual_map[idr1] = qualr2;
		
		length_sum = length_sum + double(seqr1.size());
		seqcount++;
		
	}
	r1sort.close();
	r2sort.close();


	
	if (v_nanopore == 0) {
		int readsize = int(length_sum / seqcount);
		v_message = "Mean read size after trimming: " + to_string(readsize);
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		general_log << v_message << endl;
		
		if (readsize < 100) 
		{
			v_message = " > Warning: average read size after quality trimming < 100.";
			screen_message (screen_size, 0, v_message, 1, 0);
			general_log << v_message << endl;

			if (readsize < 80) {
				v_message = " > Warning: We do not recommend using hla-mapper with this data.";
				screen_message (screen_size, 0, v_message, 1, 0);
				general_log << v_message << endl;

			}
			v_message = " > Warning: Results might be biased due to low read size.";
			screen_message (screen_size, 0, v_message, 1, 0);
			general_log << v_message << endl;
		}
	}
	
	debug_message ("Sorting sequences ... loading ... end");




	debug_message ("Sorting sequences ... separating files ... start");
	for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
	{
		if (*i ==  "") {continue;}
		screen_message (screen_size, 0, "Sorting sequences for " + *i + " ...", 2, v_quiet);
		
		unordered_map <string,int> motifs;

		string motifdbfile = "";
		if (v_rna == 1) {motifdbfile = v_db + "/motif/rna/genes/" + *i + ".txt";}
		if (v_rna == 0) {motifdbfile = v_db + "/motif/dna/genes/" + *i + ".txt";}
		

		boost::replace_all(motifdbfile, "\\ ", " ");

		ifstream motifdb (motifdbfile.c_str());
		for( std::string line; getline( motifdb, line ); )
		{
			if (line == "") {continue;}
			motifs[line] = 1;
		}
		motifdb.close();
		
		vector <string> select_data_sorted_r1;
		vector <string> select_data_sorted_r2;

		if (v_map_type == "paired") {
 
			ThreadPool pool(loop);
			std::vector< std::future<int> > results;
			int limit = motif_size;
			if (v_nanopore == 1) {limit = motif_size * 3;}
			  
			for( auto & item : r1_trim_id_map)
			  {
				  string id = item.first;
				  string r1seq = r1_trim_seq_map[id];
				  string r2seq = r2_trim_seq_map[id];
				  string r1qual = r1_trim_qual_map[id];
				  string r2qual = r2_trim_qual_map[id];

				  results.emplace_back(
										 pool.enqueue([id, r1seq, r2seq, r1qual, r2qual, &motifs, &select_data_sorted_r1, &select_data_sorted_r2,limit]
						  {
						  if (r1seq.size() < motif_size) {return 1;}
						  if (r2seq.size() < motif_size) {return 1;}
						  for (int c = 0; c < (r1seq.size() - motif_size); c++)
						  {
							  string sub = r1seq.substr(c,motif_size);
							  if ( motifs.find(sub) != motifs.end() ) {
								  mtx_map.lock();
								  select_data_sorted_r1.push_back(id + "\n" + r1seq + "\n+\n" + r1qual);
								  select_data_sorted_r2.push_back(id + "\n" + r2seq + "\n+\n" + r2qual);
								  mtx_map.unlock();
								  return 1;
							  }
							}
							  return 1;
						  })
						  );
			  }
			  for(auto && result: results){result.get();} // waiting for all threads
			
			ofstream OUTselectR1;
			string selectR1 = v_output + v_sample + "sorted_" + *i + "_R1.fastq";
			OUTselectR1.open (selectR1.c_str());

			ofstream OUTselectR2;
			string selectR2 = v_output + v_sample + "sorted_" + *i + "_R2.fastq";
			OUTselectR2.open (selectR2.c_str());
			
			for (int a = 0; a < select_data_sorted_r1.size(); a++)
			{
				  OUTselectR1 << select_data_sorted_r1[a] << endl;
				  OUTselectR2 << select_data_sorted_r2[a] << endl;
			}
			OUTselectR1.close();
			OUTselectR2.close();
			select_data_sorted_r1.clear();
			select_data_sorted_r2.clear();

			screen_message (screen_size, 0, "Sorting sequences for " + *i + " ... done", 2, v_quiet);
			
		}
		

 
		   if (v_map_type == "single") {
	
			   ThreadPool pool(loop);
			   std::vector< std::future<int> > results;
			   int limit = motif_size;
			   if (v_nanopore == 1) {limit = motif_size * 3;}
				 
			   for( auto & item : r1_trim_id_map)
				 {
					 string id = item.first;
					 string r1seq = r1_trim_seq_map[id];
					 string r1qual = r1_trim_qual_map[id];
 
					 results.emplace_back(
											pool.enqueue([id, r1seq, r1qual, &motifs, &select_data_sorted_r1,limit]
							 {
							 if (r1seq.size() < motif_size) {return 1;}
							 for (int c = 0; c < (r1seq.size() - motif_size); c++)
							 {
								 string sub = r1seq.substr(c,motif_size);
								 if ( motifs.find(sub) != motifs.end() ) {
									 mtx_map.lock();
									 select_data_sorted_r1.push_back(id + "\n" + r1seq + "\n+\n" + r1qual);
									 mtx_map.unlock();
									 return 1;
								 }
								
							 }
								 return 1;
							 })
							 );
				 }
				 for(auto && result: results){result.get();} // waiting for all threads
			   
			   ofstream OUTselectR1;
			   string selectR1 = v_output + v_sample + "sorted_" + *i + "_R0.fastq";
			   OUTselectR1.open (selectR1.c_str());

			   for (int a = 0; a < select_data_sorted_r1.size(); a++)
			   {
					 OUTselectR1 << select_data_sorted_r1[a] << endl;
			   }
			   OUTselectR1.close();
			   select_data_sorted_r1.clear();
			   select_data_sorted_r2.clear();

			   screen_message (screen_size, 0, "Sorting sequences for " + *i + " ... done", 2, v_quiet);
			   
		   }
		
	}

	screen_message (screen_size, 0, "Sorting sequences: done", 1, v_quiet);
    


   




    
	screen_message (screen_size, 0, "Scoring sequences ...", 2, v_quiet);

	boost::algorithm::erase_all(v_genes, " ");
	boost::split(v_gene_list,v_genes,boost::is_any_of(","));

	if ((v_nanopore == 0) || (v_rna == 1))
	{
	
		screen_message (screen_size, 0, "Scoring sequences ...", 2, v_quiet);

		float mapdone = 0;
		float maptotal = (v_gene_list.size()) + 1;

		for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		{
			string gene = *i;
			if (gene ==  "") {continue;}

				string v_r0_sort = v_output + v_sample + "sorted_" + gene + "_R0.fastq";
				string v_r1_sort = v_output + v_sample + "sorted_" + gene + "_R1.fastq";
				string v_r2_sort = v_output + v_sample + "sorted_" + gene + "_R2.fastq";
				string v_log = v_output + "/log/" + gene + "_minimap.log";
				
				string v_ref = "";
					if (v_rna == 0) {v_ref = "'" + v_db + "/mapper/dna/" + gene + ".fasta.mmi' ";}
					if (v_rna == 1) {v_ref = "'" + v_db + "/mapper/rna/" + gene + ".fasta.mmi' ";}
					
					string sam1 = v_output + v_sample + gene + "_minimap_1.sam";
					string sam2 = v_output + v_sample + gene + "_minimap_2.sam";
					if (v_map_type == "single") {
						v_command = v_minimap + " -x sr -a -t " + v_threads + " -o " + sam1 + " " + v_ref + " " + v_r0_sort + " 2>" + v_log;
						system(v_command.c_str());
						read_sam_dna (1, sam1, gene);
					}
					if (v_map_type == "paired") {
						v_command = v_minimap + " -x sr -a -t " + v_threads + " -o " + sam1 + " " + v_ref + " " + v_r1_sort + " 2>" + v_log;
						system(v_command.c_str());
						read_sam_dna (1, sam1, gene);
						v_command = v_minimap + " -x sr -a -t " + v_threads + " -o " + sam2 + " " + v_ref + " " + v_r2_sort + " 2>>" + v_log;
						system(v_command.c_str());
						read_sam_dna (2, sam2, gene);
					}

				
				mapdone++;
				float done = (mapdone / maptotal) * 100;
				int doneint = int(done);
				screen_message (screen_size, 0, "Scoring sequences ... " + to_string(doneint) + "% ...", 2, v_quiet);
		 }

		string v_ref = "";
		if (v_rna == 0) {v_ref = "'" + v_db + "/others/dna/others.fasta.mmi' ";}
		if (v_rna == 1) {v_ref = "'" + v_db + "/others/rna/others.fasta.mmi' ";}
		
		boost::replace_all(v_ref, "\\ ", " ");
		string sam1 = v_output + v_sample + "others_minimap_1.sam";
		string sam2 = v_output + v_sample + "others_minimap_2.sam";
		string v_log = v_output + "/log/" + "others_minimap.log";
		string v_r0_sort = v_output + v_sample + "selected.trim.R0.fastq";
		string v_r1_sort = v_output + v_sample + "selected.trim.R1.fastq";
		string v_r2_sort = v_output + v_sample + "selected.trim.R2.fastq";

		if (v_map_type == "single") {
				v_command = v_minimap + " -x sr -a -t " + v_threads + " -o " + sam1 + " " + v_ref + " " + v_r0_sort + " 2>" + v_log;
				system(v_command.c_str());
				read_sam_dna (1, sam1, "others");
		}
		if (v_map_type == "paired") {
			v_command = v_minimap + " -x sr -a -t " + v_threads + " -o " + sam1 + " " + v_ref + " " + v_r1_sort + " 2>" + v_log;
			system(v_command.c_str());
			read_sam_dna (1, sam1, "others");
			v_command = v_minimap + " -x sr -a -t " + v_threads + " -o " + sam2 + " " + v_ref + " " + v_r2_sort + " 2>>" + v_log;
			system(v_command.c_str());
			read_sam_dna (2, sam2, "others");
		}

		v_message = "Scoring reads: done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
    	
	}
	


	
	if (v_nanopore == 1) 
	{
		for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		{
			if (*i ==  "") {continue;}
			
			screen_message (screen_size, 0, "Scoring sequences for " + *i + " ...", 2, v_quiet);
			
			string v_ref = "'" + v_db + "/mapper/dna/" + *i + ".fasta.mmi' "; 
			boost::replace_all(v_ref, "\\ ", " ");
			string v_r0_sort = v_output + v_sample + "sorted_" + *i + "_R0.fastq";

			string v_log = v_output + "/log/" + *i + "_minimap.log";
			ofstream minilog;
			minilog.open (v_log.c_str());
				
			string outsamtmp =  v_output + v_sample + *i + ".tmp.sam";
			v_command = v_minimap + " -a -y -Y -t " + v_threads + " -x map-ont -o " + outsamtmp + " " + v_ref + " " + v_r0_sort;
			debug_message(v_command);
			string data = GetStdoutFromCommand(v_command.c_str());
			minilog << data;
			minilog.close();

			string outfqtmp =  v_output + v_sample + *i + ".tmp.fq";
			ofstream fqtmp;
			fqtmp.open (outfqtmp.c_str());

			ifstream SAM( outsamtmp.c_str());
			int linenumber = 1;
			for( std::string line; getline( SAM, line ); )
			{
				string item = line;
				linenumber++;
				if (item == "") {continue;}
				if (item.substr(0,1) == "@") {continue;}
				if (item.substr(0,1) == "[") {continue;}
				vector <string> fields;
				boost::split(fields,item,boost::is_any_of("\t"));
				if (fields.size() < 11) {continue;}
				
				if ((fields[1] != "0") && (fields[1] != "16")) {continue;}

				
				ProcessedSAMLine processed = processAlignment(item);
				if (processed.valid)
				{
					string id = processed.readID.id;
					string mm = processed.baseMods.mmTag;
					string ml = processed.baseMods.mlTag;
					string sequence = processed.sequence.seq;
					string qual = processed.quality.qual;
					int nm = processed.nmTag.nm;
					int size = processed.seqSize.size;
					
					if (size <= 0) {continue;}
					if (size  < long_minreadsize) {continue;}
					float ratio = float(nm) / float(size);
					if (ratio > v_tolerance) {continue;}

					string readid = id + ";" + *i;
					fqtmp << "@" << readid;
					if (mm != "") {fqtmp << "\t" << mm;}
					if (ml != "") {fqtmp << "\t" << ml;}
					fqtmp << endl;
					fqtmp << sequence << endl;
					fqtmp << "+" << endl;
					fqtmp << qual << endl;

					long_subreads[readid] = 1;
					pair <string,string> key = make_pair (readid,*i);
					long_score[key] = int(ratio * 1000);
					long_size[readid] = size;


				}
			}			
			fqtmp.close();
			SAM.close();
			removefile(outsamtmp,v_debug);

	
			
			for( std::vector<string>::const_iterator j = v_gene_list.begin(); j != v_gene_list.end(); ++j)
			{
				if (*j ==  "") {continue;}
				if (*j ==  *i) {continue;}
				
				string list = subscoring[*i];
				if (list.find(*j) == std::string::npos) {continue;}
				
				string v_ref = "'" + v_db + "/mapper/dna/" + *j + ".fasta.mmi' "; 
				boost::replace_all(v_ref, "\\ ", " ");
			
				string outsamtmp =  v_output + v_sample + *i + "." + *j + ".tmp.sam";
				v_command = v_minimap + " -a -t " + v_threads + " -x map-ont -o " + outsamtmp + " " + v_ref + " " + outfqtmp;
				if (v_nanopore == 1)
				{
					v_command = v_minimap + " -a -y -Y -t " + v_threads + " -x map-ont -o " + outsamtmp + " " + v_ref + " " + outfqtmp;
				}
				debug_message(v_command);
				string data = GetStdoutFromCommand(v_command.c_str());
				
				
				ifstream SAMSEC( outsamtmp.c_str());
				int linenumber = 1;
				for( std::string line; getline( SAMSEC, line ); )
				{
					string item = line;
					if (item == "") {continue;}
					if (item.substr(0,1) == "@") {continue;}
					if (item.substr(0,1) == "[") {continue;}
					vector <string> fields;
					boost::split(fields,item,boost::is_any_of("\t"));
					if (fields.size() < 11) {continue;}
					
					if ((fields[1] != "0") && (fields[1] != "16")) {continue;}

					ProcessedSAMLine processed = processAlignment(item);
					if (processed.valid)
					{
						string id = processed.readID.id;
						string mm = processed.baseMods.mmTag;
						string ml = processed.baseMods.mlTag;
						string sequence = processed.sequence.seq;
						string qual = processed.quality.qual;
						int nm = processed.nmTag.nm;
						int size = processed.seqSize.size;
						
						if (size <= 0) {continue;}
						if (size  < long_minreadsize) {continue;}
						float ratio = float(nm) / float(size);
						if (ratio > v_tolerance) {continue;}

						pair <string,string> key = make_pair (id,*j);
						long_score[key] = int(ratio * 1000);

					}
				}
				SAMSEC.close();
				removefile(outsamtmp,v_debug);
			}

				
			string list = subscoring[*i];
			if (list.find("others") == std::string::npos) {continue;}
				
			v_ref = "'" + v_db + "/others/dna/others.fasta.mmi' "; 
			boost::replace_all(v_ref, "\\ ", " ");
		
			outsamtmp =  v_output + v_sample + *i + ".others.tmp.sam";
			v_command = v_minimap + " -a -t " + v_threads + " -x map-ont -o " + outsamtmp + " " + v_ref + " " + outfqtmp;
			if (v_nanopore == 1) {
				v_command = v_minimap + " -a -y -Y -t " + v_threads + " -x map-ont -o " + outsamtmp + " " + v_ref + " " + outfqtmp;
			}
			debug_message(v_command);
			data = GetStdoutFromCommand(v_command.c_str());
			
			
			ifstream SAMSEC( outsamtmp.c_str());
			linenumber = 1;
			for( std::string line; getline( SAMSEC, line ); )
			{
				string item = line;
				debug_message("others, sam line number: " + to_string(linenumber));
				linenumber++;
				if (item == "") {continue;}
				if (item.substr(0,1) == "@") {continue;}
				if (item.substr(0,1) == "[") {continue;}
				vector <string> fields;
				boost::split(fields,item,boost::is_any_of("\t"));
				if (fields.size() < 11) {continue;}
				
				if ((fields[1] != "0") && (fields[1] != "16")) {continue;}

				ProcessedSAMLine processed = processAlignment(item);
				if (processed.valid)
				{
					string id = processed.readID.id;
					string mm = processed.baseMods.mmTag;
					string ml = processed.baseMods.mlTag;
					string sequence = processed.sequence.seq;
					string qual = processed.quality.qual;
					int nm = processed.nmTag.nm;
					int size = processed.seqSize.size;
					
					if (size <= 0) {continue;}
					if (size  < long_minreadsize) {continue;}
					float ratio = float(nm) / float(size);
					if (ratio > v_tolerance) {continue;}

					pair <string,string> key = make_pair (id,"others");
					long_score[key] = int(ratio * 1000);

				}
			}
			SAMSEC.close();
			removefile(outsamtmp,v_debug);
		}

	}
	

	
 
    
    
    //Addressing sequences
	
	
     v_message = "Comparing scores ...";
     screen_message (screen_size, 0, v_message, 2, v_quiet);
	 map <string,string> address_list_long;
	 map <string, string> address_list_r1;
	 
	 if (v_nanopore == 0) {

		 vector<string> v_target_list_sub;
		 boost::algorithm::erase_all(v_genes, " ");
		 string tmp = v_genes + ",others";
		 boost::split(v_target_list_sub,tmp,boost::is_any_of(","));
		 
		float progress = 0;
		float totalreads = sequence_size_r1.size();
	 
		ThreadPool poolscore(stoi(v_threads));
		std::vector< std::future<int> > resultscore;
		int readcount = 0;
		vector <string> table;
		
		if (v_map_type == "paired") {
			for(map<string,int>::iterator it = sequence_size_r1.begin(); it != sequence_size_r1.end(); ++it)
			{
				string id = it->first;
				pair <string,string> key = make_pair ("others",id);
				int sub1 = 0;
				int sub2 = 0;
				if (sequence_list_r1.find(key) != sequence_list_r1.end()){sub1 = sequence_list_r1[key];}
				if (sequence_list_r2.find(key) != sequence_list_r2.end()){sub2 = sequence_list_r2[key];}
				if ((sub1 != 0) && (sub2 == 0)){sequence_list_r2[key] = sub1;}
				if ((sub2 != 0) && (sub1 == 0)){sequence_list_r1[key] = sub2;}
			}
		}
		
		 for(map<string,int>::iterator it = sequence_size_r1.begin(); it != sequence_size_r1.end(); ++it)
		 {
			 string id = it->first;
			 
			 resultscore.emplace_back(
			 poolscore.enqueue([readcount, id, v_target_list_sub, &address_list_r1, &table, &progress, totalreads]
			   {
			 
				 map <string,int> nm_sum;
				 string table_str = id;
			 
				 int min_nm_sum = 100000;
				 string address_to = "";
				 int count = 0;
			 
				 for( std::vector<string>::const_iterator g = v_target_list_sub.begin(); g != v_target_list_sub.end(); ++g)
				 {
					 if (*g == "") {continue;}
				 
					 nm_sum[*g] = 10000;
					 pair <string,string> key = make_pair (*g,id);
				 
					 string scores = "-";
				 
					 if (v_map_type == "paired"){
						 
						 if ((sequence_list_r1.find(key) != sequence_list_r1.end()) && (sequence_list_r2.find(key) != sequence_list_r2.end())){
							 if (((sequence_list_r1[key] != 10000) && (sequence_list_r2[key] != 10000)) && ((sequence_list_r1[key] != 0) && (sequence_list_r2[key] != 0)))
							 {
								 int v_max_r1 = 0;
								 int v_max_r2 = 0;
								 v_max_r1 = int((sequence_size_r1[id] * v_tolerance));
								 v_max_r2 = int((sequence_size_r2[id] * v_tolerance));
								 
								 if (((sequence_list_r1[key]-1) <= v_max_r1) && ((sequence_list_r2[key]-1) <= v_max_r2))
								 {
									 scores = to_string(sequence_list_r1[key]) + "," + to_string(sequence_list_r2[key]);
									 if (min_nm_sum > (sequence_list_r1[key] + sequence_list_r2[key])) {min_nm_sum = (sequence_list_r1[key] + sequence_list_r2[key]);count++;}
									 nm_sum[*g] = sequence_list_r1[key] + sequence_list_r2[key];
								 }
							 }
						 }
					 }
					 
					 if (v_map_type == "single"){
						 if (sequence_list_r1.find(key) != sequence_list_r1.end()){
							 if ((sequence_list_r1[key] != 10000) && (sequence_list_r1[key] != 0))
							 {
								 int v_max_r1 = 0;
								 v_max_r1 = int((sequence_size_r1[id] * v_tolerance));
								 if ((sequence_list_r1[key]-1) <= v_max_r1)
								 {
									 scores = to_string(sequence_list_r1[key]);
									 if (min_nm_sum > sequence_list_r1[key] ) {min_nm_sum = (sequence_list_r1[key]);count++;}
									 nm_sum[*g] = sequence_list_r1[key];
								 }
							 }
						}
					 }
					
					 table_str.append ("\t" + scores);
			 }
			 
				 if (count >= 1)
				 {
					 int count_min_nm_sum = 0;
					 for( std::vector<string>::const_iterator g = v_target_list_sub.begin(); g != v_target_list_sub.end(); ++g)
					 {
						 if (nm_sum[*g] == min_nm_sum)
						 {
							 count_min_nm_sum++;
							 address_to = address_to + "," + *g;
							 pair <string,string> key = make_pair (*g,id);
							 mtx_map.lock();
							 sequence_address[key] = 1;
							 mtx_map.unlock();
						 }
					 }
					 
					 if (address_to != "") {
						 mtx_map.lock();
						 address_list_r1[id] = address_to;
						 mtx_map.unlock();
					 }
					 
				 }
				
				 
				 string subaddress = address_to;
				 if (subaddress == "") {subaddress = ",-";}
				 subaddress = subaddress.substr(1);
				 
				 table_str.append("\t" + subaddress);
				 table_str.append("\n");
				 mtx_map.lock();
				 table.push_back(table_str);
				 progress++;
				 float ratio = ((progress / totalreads) * 100);
				 int ratioint = int(ratio);
				 v_message = "Comparing scores ... " + to_string(ratioint) + " % ";
				 screen_message (screen_size, 0, v_message, 2, v_quiet);
				 mtx_map.unlock();
				 return 1;
			   })
			 );
		 }
		for(auto && result: resultscore){result.get();} // waiting for all threads

		
		
		string v_add = v_output + v_sample_sub + ".addressing_table.txt";
		ofstream ADD;
		ADD.open (v_add.c_str());
			
		ADD << "Read";
		for( std::vector<string>::const_iterator g = v_target_list_sub.begin(); g != v_target_list_sub.end(); ++g)
		{
		   if (*g == "") {continue;}
		   ADD << "\t" << *g;
		}
		ADD << "\tTarget" << endl;
		for (auto & item : table)
		{
			ADD << item;
		}
		ADD.close();
		 
		 v_message = "Comparing scores: done";
		 screen_message (screen_size, 0, v_message, 1, v_quiet);
    
	}



	 if (v_nanopore == 1)
	 {
		vector<string> v_target_list_sub;
		boost::algorithm::erase_all(v_genes, " ");
		boost::split(v_target_list_sub,v_genes,boost::is_any_of(","));
		
		string v_add = v_output + v_sample_sub + ".addressing_table.txt";
		ofstream ADD;
		ADD.open (v_add.c_str());
			
		ADD << "subRead\tSize";
		for (auto gene : v_target_list_sub)
		{
			if (gene == "") {continue;}
			ADD << "\t" << gene;
		}
		ADD << "\tOthers";
		ADD << "\tTarget" << endl;
		
		
		vector <string> v_target_list_sub_tmp = v_target_list_sub;
		v_target_list_sub_tmp.push_back("others");
		
		for (auto item : long_subreads)
		{
			string read = item.first;
			
			ADD << read;
			vector <string> read_data;
			boost::split(read_data,read,boost::is_any_of(";"));
			string valid = read_data[1];
			ADD << "\t" << long_size[read];
			
			int minscore = 10000;
			string mingene = "";
			
			
			for (auto gene : v_target_list_sub_tmp)
			{
				if (gene == "") {continue;}
				pair <string,string> key = make_pair (read,gene);
				string nm = "-";
				
				
				if (long_score.find(key) != long_score.end()) {nm = to_string(long_score[key]);}
				ADD << "\t" << nm;
				
				if (nm != "-") {
					int currentscore = stoi(nm);
					if (minscore > currentscore){minscore = currentscore; mingene = gene; continue;}
					if (minscore == currentscore){mingene.append("," + gene); continue;}
				}
			}
			
			float ratio = float(minscore) / float(long_size[read]);
			
			if ((mingene == valid) && (ratio <= v_tolerance))
			{
				ADD << "\t" << valid << endl; 
				address_list_long[read] = valid;
			}
			else {ADD << "\t-" << endl;}
			
		}
 		 v_message = "Comparing scores: done";
		 screen_message (screen_size, 0, v_message, 1, v_quiet);
		 
	 }
	 


    
	
	
	

	
	
	
	// Creating fastq after filtering
    if (v_nanopore == 0) {
    
		// Creating fastq after filtering
		unordered_map <string,string> original_data_r1;
		unordered_map <string,string> original_data_r2;
		unordered_map <string,string> original_data_r1_trim;
		unordered_map <string,string> original_data_r2_trim;
		vector <int> list_of_read_sizes;
		
		v_message = "Making fastq ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);

		string r1_original = v_output + v_sample + "selected.R1.fastq";
		string r2_original = v_output + v_sample + "selected.R2.fastq";
		string r1_original_trim = v_output + v_sample + "selected.trim.R1.fastq";
		string r2_original_trim = v_output + v_sample + "selected.trim.R2.fastq";

		if (v_map_type == "single") {
			r1_original = v_output + v_sample + "selected.R0.fastq";
			r1_original_trim = v_output + v_sample + "selected.trim.R0.fastq";
		}

		if (! fileExists(r1_original)) {warnings.push_back("Something went wrong!"); return;}

		if (v_map_type == "paired") {
			if (! fileExists(r2_original)) {warnings.push_back("Something went wrong!"); return;}
		}

		debug_message("Loading fastq ... start");
		ifstream R1( r1_original.c_str());
		ifstream R2( r2_original.c_str());
		for( std::string line; getline( R1, line ); )
		{
			string id = line;
			getline( R1, line );
			string seq = line;
			getline( R1, line );
			string info = line;
			getline( R1, line );
			string qual = line;
			list_of_read_sizes.push_back(seq.size());
			vector<string> read_id;
			boost::split(read_id,id,boost::is_any_of(" "));
			
			original_data_r1[read_id[0]] = id + "\n" + seq + "\n" + info + "\n" + qual;
	 
			getline( R2, line );
			id = line;
			getline( R2, line );
			seq = line;
			getline( R2, line );
			info = line;
			getline( R2, line );
			qual = line;
			original_data_r2[read_id[0]] = id + "\n" + seq + "\n" + info + "\n" + qual;
		}
		R1.close();
		R2.close();
		
		int total_size = 0;
		int count_reads = 0;
		for (auto &&item: list_of_read_sizes)
		{
			total_size = total_size + item;
			count_reads++;
		}
		if (count_reads > 0) {read_mean_size = (total_size / count_reads);}
		if (count_reads == 0) {read_mean_size = 0;}
		list_of_read_sizes.clear();

		
		ifstream R1t( r1_original_trim.c_str());
		ifstream R2t( r2_original_trim.c_str());
		for( std::string line; getline( R1t, line ); )
		{
			string id = line;
			getline( R1t, line );
			string seq = line;
			getline( R1t, line );
			string info = line;
			getline( R1t, line );
			string qual = line;
			vector<string> read_id;
			boost::split(read_id,id,boost::is_any_of(" "));

			original_data_r1_trim[read_id[0]] = seq + "\n" + info + "\n" + qual;
			getline( R2t, line );
			id = line;
			getline( R2t, line );
			seq = line;
			getline( R2t, line );
			info = line;
			getline( R2t, line );
			qual = line;
			original_data_r2_trim[read_id[0]] = seq + "\n" + info + "\n" + qual;
		 }
		 R1t.close();
		 R2t.close();
		
		debug_message("Loading fastq ... done");


		if (v_map_type == "paired") {
		   for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		   {
			   if (*i == "") {continue;}

			   string gene = *i;
			   
			   v_message = "Making fastq for " + *i + " ...";
			   screen_message (screen_size, 0, v_message, 2, v_quiet);
			   
			   string sort = v_output + v_sample + "sorted_" + *i + "_R1.fastq";
			   
			   debug_message("Loading sorted fastq ... start");
			   map <string,int> ids;
			   ifstream idsrec( sort.c_str());
			   for( std::string line; getline( idsrec, line ); )
			   {
				   string id = line;
				   getline( R1t, line );
				   string seq = line;
				   getline( R1t, line );
				   string info = line;
				   getline( R1t, line );
				   string qual = line;
				   
				   vector <string> read_id;
				   boost::split(read_id,id,boost::is_any_of(" "));
				   ids[read_id[0]] = 1;
			   }
			   idsrec.close();
			   debug_message("Loading sorted fastq ... end");
	  

			   int size = gene_opt_end[gene] - gene_opt_start[gene];
			   int downS = (downsampling * size) / read_mean_size;
			   int downS_counter = 0;
			   debug_message("Size parameters done");
			   

			   string v_out_R1 = v_output + v_sample + *i + "_R1.fastq";
			   ofstream OUT_R1;
			   OUT_R1.open (v_out_R1.c_str());
			   
			   string v_out_R2 = v_output + v_sample + *i + "_R2.fastq";
			   ofstream OUT_R2;
			   OUT_R2.open (v_out_R2.c_str());

			   string v_out_clean_R1 = v_output + v_sample + *i + ".trim.R1.fastq";
			   ofstream OUT_clean_R1;
			   OUT_clean_R1.open (v_out_clean_R1.c_str());

			   string v_out_clean_R2 = v_output + v_sample + *i + ".trim.R2.fastq";
			   ofstream OUT_clean_R2;
			   OUT_clean_R2.open (v_out_clean_R2.c_str());

			   debug_message("Writting fastq start");

			   for (auto & id : ids)
			   {
				   
				   	vector <string> data_split_r1;
				   	boost::split(data_split_r1,original_data_r1[id.first],boost::is_any_of("\n"));

				   	pair <string,string> key = make_pair (gene,id.first.substr(1));
				   	if (sequence_address.find(key) == sequence_address.end()) {continue;}
	   
				   	vector <string> data_split_r1_trim;
				   	boost::split(data_split_r1_trim,original_data_r1_trim[id.first],boost::is_any_of("\n"));
	   
					vector <string> data_split_r2;
					boost::split(data_split_r2,original_data_r2[id.first],boost::is_any_of("\n"));
					
					vector <string> data_split_r2_trim;
					boost::split(data_split_r2_trim,original_data_r2_trim[id.first],boost::is_any_of("\n"));
				   
				   

				   	OUT_R1 << data_split_r1[0] << endl;
				   	OUT_R1 << data_split_r1[1] << endl;
				   	OUT_R1 << data_split_r1[2] << endl;
				   	OUT_R1 << data_split_r1[3] << endl;
				   	OUT_R2 << data_split_r2[0] << endl;
				   	OUT_R2 << data_split_r2[1] << endl;
				   	OUT_R2 << data_split_r2[2] << endl;
				   	OUT_R2 << data_split_r2[3] << endl;

				   if (downS_counter < downS) {
							   OUT_clean_R1 << id.first + " 1:trim" << endl;
							   OUT_clean_R1 << data_split_r1_trim[0] << endl;
							   OUT_clean_R1 << data_split_r1_trim[1] << endl;
							   OUT_clean_R1 << data_split_r1_trim[2] << endl;
							   OUT_clean_R2 << id.first + " 2:trim" << endl;
							   OUT_clean_R2 << data_split_r2_trim[0] << endl;
							   OUT_clean_R2 << data_split_r2_trim[1] << endl;
							   OUT_clean_R2 << data_split_r2_trim[2] << endl;
				   }
					downS_counter++;
					continue;
			   }
			   debug_message("Writting fastq end");
			   OUT_R1.close();
			   OUT_R2.close();
			   OUT_clean_R1.close();
			   OUT_clean_R2.close();
		   }
		}

		
		if (v_map_type == "single") {
			for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
			{
				if (*i == "") {continue;}

				string gene = *i;
				
				v_message = "Making fastq for " + *i + " ...";
				screen_message (screen_size, 0, v_message, 2, v_quiet);

				string sort = v_output + v_sample + "sorted_" + *i + "_R0.fastq";
				
				map <string,int> ids;
				ifstream idsrec( sort.c_str());
				for( std::string line; getline( idsrec, line ); )
				{
					string id = line;
					getline( R1t, line );
					string seq = line;
					getline( R1t, line );
					string info = line;
					getline( R1t, line );
					string qual = line;
					vector <string> read_id;
					boost::split(read_id,id,boost::is_any_of(" "));
					ids[read_id[0]] = 1;
				}
				idsrec.close();
				
				
				
				

				int size = gene_opt_end[gene] - gene_opt_start[gene];
				int downS = (downsampling * size) / read_mean_size;
				int downS_counter = 0;

				
				string v_out_R1 = v_output + v_sample + *i + "_R0.fastq";
				ofstream OUT_R1;
				OUT_R1.open (v_out_R1.c_str());
				
				string v_out_singlet = v_output + v_sample + *i + ".trim.R0.fastq";
				ofstream OUT_singlet;
				OUT_singlet.open (v_out_singlet.c_str());
				
				for (auto & id : ids)
				{
					vector <string> data_split_r1;
					boost::split(data_split_r1,original_data_r1[id.first],boost::is_any_of("\n"));
					
					pair <string,string> key = make_pair (gene,id.first.substr(1));
					if (sequence_address.find(key) == sequence_address.end()) {continue;}
		
					vector <string> data_split_r1_trim;
					boost::split(data_split_r1_trim,original_data_r1_trim[id.first],boost::is_any_of("\n"));
	  
	 
					OUT_R1 << data_split_r1[0] << endl;
					OUT_R1 << data_split_r1[1] << endl;
					OUT_R1 << data_split_r1[2] << endl;
					OUT_R1 << data_split_r1[3] << endl;

					if (downS_counter < downS) {
						OUT_singlet << id.first << " 1:trim" << endl;
						OUT_singlet << data_split_r1_trim[0] << endl;
						OUT_singlet << data_split_r1_trim[1] << endl;
						OUT_singlet << data_split_r1_trim[2] << endl;
					}
					downS_counter++;
					continue;
				}
				OUT_R1.close();
				OUT_singlet.close();
			}
		}

		v_message = "Making fastq: done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	}

    
	
	if (v_nanopore == 1) {
		for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		{
		   if (*i == "") {continue;}

		   string gene = *i;
		   
		   v_message = "Making fastq files for " + *i + " ...";
		   screen_message (screen_size, 0, v_message, 2, v_quiet);
		   
		   string outfqtmp =  v_output + v_sample + *i + ".tmp.fq";
		   string outfqfinal = v_output + v_sample + *i + "_R0.fastq";
		   
			ofstream OUT_FINAL;
			OUT_FINAL.open (outfqfinal.c_str());
			ifstream FQ( outfqtmp.c_str());
			for( std::string line; getline( FQ, line ); )
			{
				string read = line;
				vector <string> data;
				boost::split(data,read,boost::is_any_of("\t"));
				string subread = data[0].substr(1);

				getline( FQ, line );
				string seq = line;
				getline( FQ, line );
				string info = line;
				getline( FQ, line );
				string qual = line;
				
				if (address_list_long.find(subread) != address_list_long.end())
				{
					if (address_list_long[subread] == gene){
						OUT_FINAL << read << endl;
						OUT_FINAL << seq << endl;
						OUT_FINAL << info << endl;
						OUT_FINAL << qual << endl;
					}
				}
				
			}
			FQ.close();
			OUT_FINAL.close();
		   
		}
		v_message = "Making fastq: done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	}
	
	debug_message("Fastq done!");

	
	
	
	
	
	




	if ((v_skiptyping == 0) && (v_nanopore == 0))
	{
		v_message = "Performing adjustments ...";
        	screen_message (screen_size, 0, v_message, 2, v_quiet);
		
		v_command = "mkdir " + v_output + "/references/";
		GetStdoutFromCommand(v_command.c_str());
		
		float genecount = 0;
		for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		{
			if (*i == "") {continue;}
			string gene = *i;
			if (gene_adj[gene] != "YES") {continue;}
			genecount++;
		}
		float thpergene = (stof(v_threads) / genecount);
		if (thpergene < 1) {thpergene = 1;}
		string thpergenestr = to_string(int(thpergene));
		
		ThreadPool pooladj(stoi(v_threads));
		std::vector< std::future<int> > results_adj;
		
		

		
		
		for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		{
			if (*i == "") {continue;}
			string gene = *i;
			if (gene_adj[gene] != "YES") {continue;}
			
			results_adj.emplace_back(
			pooladj.enqueue([gene,thpergenestr]
			   {
			
					string cmd = "mkdir " + v_output + "/references/" + gene;
					GetStdoutFromCommand(cmd.c_str());
					string v_log = v_output + "/log/" + gene + ".reference.log";
					string samout = v_output + "/references/" + gene + "/"+ gene + ".sam";
					string v_ref = "";
					if (v_rna == 0) {v_ref = v_db + "/mapper/dna/" + gene + ".fasta";}
					if (v_rna == 1) {v_ref = v_db + "/mapper/rna/" + gene + ".imgt_selected.fas";}
					
					string fq0 = v_output + v_sample + gene + ".trim.R0.fastq";
					string fq1 = v_output + v_sample + gene + ".trim.R1.fastq";
					string fq2 = v_output + v_sample + gene + ".trim.R2.fastq";

					map <string,string> reference_sequences;
					ifstream fas (v_ref.c_str());
					string id = "";
					for( std::string line; getline( fas, line ); )
					{
						if (line == "") {continue;}
						if (line.substr(0,1) == ">") {id = line.substr(1); continue;}
						reference_sequences[id].append(line);
					}
					fas.close();
					
					if (v_map_type == "single") {v_command = v_bwa + " mem -a -t " + thpergenestr + " -o " + samout + " '" + v_ref + "' " + fq0 + " 2>" + v_log;}
					if (v_map_type == "paired") {v_command = v_bwa + " mem -a -t " + thpergenestr + " -o " + samout + " " + v_ref + " " + fq1 + " " + fq2 + " 2>" + v_log;}
					system(v_command.c_str());

					

					if (! fileExists(samout.c_str())) {cout << endl << "Something went wrong!" << endl; return 1;}
					ifstream sam (samout.c_str());


					map <string,float> refsize;
					map <pair<string,string>,string> refdata;
					map <string,int> reads;

					for( std::string line; getline( sam, line ); )
					{
						if (line == "") {continue;}
						if (line.substr(0,3) == "@SQ") {
							vector <string> data;
							boost::split(data,line,boost::is_any_of("\t"));
							string ref = data[1].substr(3);
							vector <string> reflength;
							boost::split(reflength,data[2],boost::is_any_of(":"));
							refsize[ref] = stof(reflength[1]);
							continue;
						}
						vector <string> data;
						boost::split(data,line,boost::is_any_of("\t"));
						if (data.size() < 11) {continue;}
						string read = data[0];
						reads[read] = 1;
						string flag = data[1];
						string ref = data[2];
						
						if (v_rna == 1)
						{
							size_t substring_length = ref.find("_nuc");
							if (substring_length == 0){continue;}
						}
						
						if (ref == "*") {continue;}
						string nmtext = data[11];
						string nm = nmtext.substr(5);
						pair <string,string> key = make_pair(ref,read);
						refdata[key].append(";" + nm);
					}
					sam.close();
					if (refdata.size() == 0) {cout << endl << "Something went wrong!" << endl; return 1;}



					map <string,int> ref_abundance;
					map <string,int> ref_noise;
					int maxmiss = read_mean_size * v_tolerance;

					for (auto item : refdata)
					{
						string ref = item.first.first;
						string read = item.first.second;
						string nms = item.second;
						string nm = nms.substr(1);
						
						vector <string> data;
						boost::split(data,nm,boost::is_any_of(";"));
						if (v_map_type == "paired") {if (data.size() < 2) {continue;}}
						
						if (stoi(data[0]) > maxmiss) {continue;}
						if (v_map_type == "paired") {
							if (stoi(data[1]) > maxmiss) {continue;}
						}
						
						ref_abundance[ref]++;
						if (v_map_type == "paired") { ref_noise[ref] = ref_noise[ref] + stoi(data[0]) + stoi(data[1]);}
						if (v_map_type == "single") { ref_noise[ref] = ref_noise[ref] + stoi(data[0]);}

					}

					map <float,string> ref_scores; 					
					for (auto item : ref_abundance)
					{
						string ref = item.first;
						int ab = item.second;
						int noise = ref_noise[ref];

						float score = (float(ab) * float(read_mean_size)) - noise;
						float score_norm = score / refsize[ref];
						ref_scores[score_norm].append(";" + ref);
					}

					vector <string> reflist;
					float maxscore = 0;
					for (auto iter = ref_scores.rbegin(); iter != ref_scores.rend(); ++iter) {
						float value = iter->first;
						if (maxscore == 0) {maxscore = value;}
						
						if ((value / maxscore) < 0.5) {break;}
						vector <string> ids;
						boost::split(ids,iter->second,boost::is_any_of(";"));
						for (auto item : ids) {if (item == "") {continue;} reflist.push_back(item);}
					}
					
					//debug_message("Pairing...");
					
					
					map <string,int> used;
					map <float,string> pair_scores;
					for (auto alleleA : reflist)
					{
						for (auto alleleB : reflist)
						{
							if (used.find(alleleB) != used.end()) {continue;}
							
							float readcountA = 0;
							float readcountB = 0;
							float readmissA = 0;
							float readmissB = 0;
							
							if (v_map_type == "paired") {
								for (auto item : reads)
								{
									string read = item.first;

									pair <string,string> keyA = make_pair(alleleA,read);
									string nmAs = ";100;100";
									if (refdata.find(keyA) != refdata.end()) { nmAs = refdata[keyA];}
									pair <string,string> keyB = make_pair(alleleB,read);
									string nmBs = ";100;100";
									if (refdata.find(keyB) != refdata.end()) { nmBs = refdata[keyB];}

									string nmA = nmAs.substr(1);
									string nmB = nmBs.substr(1);
									vector <string> dataA;
									boost::split(dataA,nmA,boost::is_any_of(";"));
									vector <string> dataB;
									boost::split(dataB,nmB,boost::is_any_of(";"));
									if ((dataA.size() < 2) && (dataB.size() < 2)) {continue;}
									
									if (dataA.size() == 1) {dataA.push_back("100");}
									if (dataB.size() == 1) {dataB.push_back("100");}

									int nmAint = stoi(dataA[0]) + stoi(dataA[1]);
									int nmBint = stoi(dataB[0]) + stoi(dataB[1]);
							
							
									if (nmAint == nmBint)
									{
										readcountA = readcountA + 0.5; readmissA = readmissA + (nmAint * 0.5); 
										readcountB = readcountB + 0.5; readmissB = readmissB + (nmBint * 0.5); 
										continue;
									}
									if (nmAint > nmBint)
									{
										readcountB++; readmissB = readmissB + nmBint; 
										continue;
									}
									if (nmAint < nmBint)
									{
										readcountA++; readmissA = readmissA + nmAint; 
										continue;
									}
									
								}
							}
							
							if (v_map_type == "single") {
								for (auto item : reads)
								{
									string read = item.first;

									pair <string,string> keyA = make_pair(alleleA,read);
									string nmAs = ";100";
									if (refdata.find(keyA) != refdata.end()) { nmAs = refdata[keyA];}
									pair <string,string> keyB = make_pair(alleleB,read);
									string nmBs = ";100";
									if (refdata.find(keyB) != refdata.end()) { nmBs = refdata[keyB];}

									string nmA = nmAs.substr(1);
									string nmB = nmBs.substr(1);
									vector <string> dataA;
									boost::split(dataA,nmA,boost::is_any_of(";"));
									vector <string> dataB;
									boost::split(dataB,nmB,boost::is_any_of(";"));

									int nmAint = stoi(dataA[0]);
									int nmBint = stoi(dataB[0]);
							
									if (nmAint == nmBint)
									{
										readcountA = readcountA + 0.5; readmissA = readmissA + (nmAint * 0.5); 
										readcountB = readcountB + 0.5; readmissB = readmissB + (nmBint * 0.5); 
										continue;
									}
									if (nmAint > nmBint)
									{
										readcountB++; readmissB = readmissB + nmBint; 
										continue;
									}
									if (nmAint < nmBint)
									{
										readcountA++; readmissA = readmissA + nmAint; 
										continue;
									}
									
								}
							}

							float scoreA = ((readcountA * float(read_mean_size)) - readmissA) / refsize[alleleA];
							float scoreB = ((readcountB * float(read_mean_size)) - readmissB) / refsize[alleleB];
							float score_norm = (scoreA + scoreB) / 2;
							
							pair_scores[score_norm].append(alleleA + "\t" + alleleB + "\n");
							
							if (v_debug == 1) {
								cout << alleleA << "\t" << alleleB << "\t" << score_norm << endl;
							}
							
							used[alleleA] = 1;
						}
					}
					
					
					int catched = 0;
					vector <string> list_of_pairs;
					for (auto iter = pair_scores.rbegin(); iter != pair_scores.rend(); ++iter) {
						float value = iter->first;
						string pairs = iter->second;
						vector <string> data;
						boost::split(data,pairs,boost::is_any_of("\n"));
						for (auto item: data)
						{
							if (item == "") {continue;}
							catched++;
							list_of_pairs.push_back(item);
							debug_message("Adding pair " + item + " to the adjust list!");
						}
						if (catched > 15) {break;}
					}
					
					string refout = v_output + "/references/" + gene + "/"+ gene + ".references.fas";
					ofstream refoutfas;
					refoutfas.open (refout.c_str());
					used.clear();
					for (auto item: list_of_pairs)
					{
						if (item == "") {continue;}

						vector <string> data;
						boost::split(data,item,boost::is_any_of("\t"));
						string alleleA = data[0];
						string alleleB = data[1];
						string seqA = reference_sequences[alleleA];
						string seqB = reference_sequences[alleleB];
						if ((seqA != "") &&  (used.find(alleleA) == used.end()))
						{
							refoutfas << ">" << alleleA << endl;
							refoutfas << seqA << endl;

						}
						if ((seqB != "") &&  (used.find(alleleB) == used.end()))
						{
							refoutfas << ">" << alleleB << endl;
							refoutfas << seqB << endl;
						}
						used[alleleA] = 1;
						used[alleleB] = 1;
					}

					if (! fileExists(refout)) {cout << endl << "Something went wrong!" << endl; return 1;}
					
					fq0 = v_output + v_sample + gene + ".trim.R0.fastq";
					fq1 = v_output + v_sample + gene + ".trim.R1.fastq";
					fq2 = v_output + v_sample + gene + ".trim.R2.fastq";
					v_log = v_output + "/log/" + gene + "_minimap.reference.log";
					string sam1 = v_output + "/references/" + gene + "/" + gene + "_reference_1.sam";
					string sam2 = v_output + "/references/" + gene + "/" + gene + "_reference_2.sam";

					if (v_map_type == "single") {
						v_command = v_minimap + " -x sr -a -t " + thpergenestr + " -o " + sam1 + " " + refout + " " + fq0 + " 2>" + v_log;
						system(v_command.c_str());
						mtx_map.lock();
						read_sam_dna (1, sam1, gene);
						mtx_map.unlock();
					}
					if (v_map_type == "paired") {
						v_command = v_minimap + " -x sr -a -t " + thpergenestr + " -o " + sam1 + " " + refout + " " + fq1 + " 2>" + v_log;
						system(v_command.c_str());
						mtx_map.lock();
						read_sam_dna (1, sam1, gene);
						mtx_map.unlock();
						v_command = v_minimap + " -x sr -a -t " + thpergenestr + " -o " + sam2 + " " + refout + " " + fq2 + " 2>>" + v_log;
						system(v_command.c_str());
						mtx_map.lock();
						read_sam_dna (2, sam2, gene);
						mtx_map.unlock();
					}
					
					removefile(samout,v_debug);
					

				 return 1;
			   })
			 );
			
		}
		
		for(auto && result: results_adj){result.get();} // waiting for all threads
		v_message = "Performing adjustments: done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		
		debug_message("Fastq done!");
		
		
		
		
		
		
		
		


		v_message = "Comparing scores ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);
		sequence_address.clear();
		address_list_r1.clear();
		
		vector<string> v_target_list_sub;
		boost::algorithm::erase_all(v_genes, " ");
		string tmp = v_genes + ",others";
		boost::split(v_target_list_sub,tmp,boost::is_any_of(","));
		 
		float progress = 0;
		float totalreads = sequence_size_r1.size();
	 
		ThreadPool poolscore(stoi(v_threads));
		std::vector< std::future<int> > resultscore;
		int readcount = 0;
		vector <string> table;
		
		if (v_map_type == "paired") {
			for(map<string,int>::iterator it = sequence_size_r1.begin(); it != sequence_size_r1.end(); ++it)
			{
				string id = it->first;
				pair <string,string> key = make_pair ("others",id);
				int sub1 = 0;
				int sub2 = 0;
				if (sequence_list_r1.find(key) != sequence_list_r1.end()){sub1 = sequence_list_r1[key];}
				if (sequence_list_r2.find(key) != sequence_list_r2.end()){sub2 = sequence_list_r2[key];}
				if ((sub1 != 0) && (sub2 == 0)){sequence_list_r2[key] = sub1;}
				if ((sub2 != 0) && (sub1 == 0)){sequence_list_r1[key] = sub2;}
			}
		}
		
		for(map<string,int>::iterator it = sequence_size_r1.begin(); it != sequence_size_r1.end(); ++it)
		{
			string id = it->first;
			 
			resultscore.emplace_back(
			poolscore.enqueue([readcount, id, v_target_list_sub, &address_list_r1, &table, &progress, totalreads]
			   {
			 
				 map <string,int> nm_sum;
				 string table_str = id;
			 
				 int min_nm_sum = 100000;
				 string address_to = "";
				 int count = 0;
			 
				 for( std::vector<string>::const_iterator g = v_target_list_sub.begin(); g != v_target_list_sub.end(); ++g)
				 {
					 if (*g == "") {continue;}
				 
					 nm_sum[*g] = 10000;
					 pair <string,string> key = make_pair (*g,id);
				 
					 string scores = "-";
				 
					 if (v_map_type == "paired"){
						 
						 if ((sequence_list_r1.find(key) != sequence_list_r1.end()) && (sequence_list_r2.find(key) != sequence_list_r2.end())){
							 if (((sequence_list_r1[key] != 10000) && (sequence_list_r2[key] != 10000)) && ((sequence_list_r1[key] != 0) && (sequence_list_r2[key] != 0)))
							 {
								 int v_max_r1 = 0;
								 int v_max_r2 = 0;
								 v_max_r1 = int((sequence_size_r1[id] * v_tolerance));
								 v_max_r2 = int((sequence_size_r2[id] * v_tolerance));
								 
								 if (((sequence_list_r1[key]-1) <= v_max_r1) && ((sequence_list_r2[key]-1) <= v_max_r2))
								 {
									 scores = to_string(sequence_list_r1[key]) + "," + to_string(sequence_list_r2[key]);
									 if (min_nm_sum > (sequence_list_r1[key] + sequence_list_r2[key])) {min_nm_sum = (sequence_list_r1[key] + sequence_list_r2[key]);count++;}
									 nm_sum[*g] = sequence_list_r1[key] + sequence_list_r2[key];
								 }
							 }
						 }
					 }
					 
					 if (v_map_type == "single"){
						 if (sequence_list_r1.find(key) != sequence_list_r1.end()){
							 if ((sequence_list_r1[key] != 10000) && (sequence_list_r1[key] != 0))
							 {
								 int v_max_r1 = 0;
								 v_max_r1 = int((sequence_size_r1[id] * v_tolerance));
								 if ((sequence_list_r1[key]-1) <= v_max_r1)
								 {
									 scores = to_string(sequence_list_r1[key]);
									 if (min_nm_sum > sequence_list_r1[key] ) {min_nm_sum = (sequence_list_r1[key]);count++;}
									 nm_sum[*g] = sequence_list_r1[key];
								 }
							 }
						}
					 }
					
					 table_str.append ("\t" + scores);
			}
			 
			if (count >= 1)
			 {
				 int count_min_nm_sum = 0;
				 for( std::vector<string>::const_iterator g = v_target_list_sub.begin(); g != v_target_list_sub.end(); ++g)
				 {
					 if (nm_sum[*g] == min_nm_sum)
					 {
						 count_min_nm_sum++;
						 address_to = address_to + "," + *g;
						 pair <string,string> key = make_pair (*g,id);
						 mtx_map.lock();
						 sequence_address[key] = 1;
						 mtx_map.unlock();
					 }
				 }
				 
				 if (address_to != "") {
					 mtx_map.lock();
					 address_list_r1[id] = address_to;
					 mtx_map.unlock();
				 }
				 
			}
				
				 
				 string subaddress = address_to;
				 if (subaddress == "") {subaddress = ",-";}
				 subaddress = subaddress.substr(1);
				 
				 table_str.append("\t" + subaddress);
				 table_str.append("\n");
				 mtx_map.lock();
				 table.push_back(table_str);
				 progress++;
				 float ratio = ((progress / totalreads) * 100);
				 int ratioint = int(ratio);
				 v_message = "Comparing scores ... " + to_string(ratioint) + " % ";
				 screen_message (screen_size, 0, v_message, 2, v_quiet);
				 mtx_map.unlock();
				 return 1;
			   })
			 );
		}
		for(auto && result: resultscore){result.get();} // waiting for all threads

		


		string v_add = v_output + v_sample_sub + ".addressing_table.txt";
		ofstream ADD;
		ADD.open (v_add.c_str());
			
		ADD << "Read";
		for( std::vector<string>::const_iterator g = v_target_list_sub.begin(); g != v_target_list_sub.end(); ++g)
		{
		   if (*g == "") {continue;}
		   ADD << "\t" << *g;
		}
		ADD << "\tTarget" << endl;
		for (auto & item : table)
		{
			ADD << item;
		}
		ADD.close();
		 
		v_message = "Comparing scores: done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		
		
		
		
		
		
		
		
		v_message = "Updating fastq ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);

		unordered_map <string,string> original_data_r1;
		unordered_map <string,string> original_data_r2;
		unordered_map <string,string> original_data_r1_trim;
		unordered_map <string,string> original_data_r2_trim;
		vector <int> list_of_read_sizes;
		
		v_message = "Making fastq ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);

		string r1_original = v_output + v_sample + "selected.R1.fastq";
		string r2_original = v_output + v_sample + "selected.R2.fastq";
		string r1_original_trim = v_output + v_sample + "selected.trim.R1.fastq";
		string r2_original_trim = v_output + v_sample + "selected.trim.R2.fastq";
		if (v_map_type == "single") {
			r1_original = v_output + v_sample + "selected.R0.fastq";
			r1_original_trim = v_output + v_sample + "selected.trim.R0.fastq";
		}

		if (! fileExists(r1_original)) {warnings.push_back("Something went wrong!"); return;}
		if (v_map_type == "paired") {
			if (! fileExists(r2_original)) {warnings.push_back("Something went wrong!"); return;}
		}
		
		debug_message("Loading fastq ... start");
		ifstream R1( r1_original.c_str());
		ifstream R2( r2_original.c_str());
		for( std::string line; getline( R1, line ); )
		{
			string id = line;
			getline( R1, line );
			string seq = line;
			getline( R1, line );
			string info = line;
			getline( R1, line );
			string qual = line;
			list_of_read_sizes.push_back(seq.size());
			vector<string> read_id;
			boost::split(read_id,id,boost::is_any_of(" "));
			
			original_data_r1[read_id[0]] = id + "\n" + seq + "\n" + info + "\n" + qual;
	 
			getline( R2, line );
			id = line;
			getline( R2, line );
			seq = line;
			getline( R2, line );
			info = line;
			getline( R2, line );
			qual = line;
			original_data_r2[read_id[0]] = id + "\n" + seq + "\n" + info + "\n" + qual;
		}
		R1.close();
		R2.close();
		
		int total_size = 0;
		int count_reads = 0;
		for (auto &&item: list_of_read_sizes)
		{
			total_size = total_size + item;
			count_reads++;
		}
		if (count_reads > 0) {read_mean_size = (total_size / count_reads);}
		if (count_reads == 0) {read_mean_size = 0;}
		list_of_read_sizes.clear();

		
		ifstream R1t( r1_original_trim.c_str());
		ifstream R2t( r2_original_trim.c_str());
		for( std::string line; getline( R1t, line ); )
		{
			string id = line;
			getline( R1t, line );
			string seq = line;
			getline( R1t, line );
			string info = line;
			getline( R1t, line );
			string qual = line;
			vector<string> read_id;
			boost::split(read_id,id,boost::is_any_of(" "));

			original_data_r1_trim[read_id[0]] = seq + "\n" + info + "\n" + qual;
			getline( R2t, line );
			id = line;
			getline( R2t, line );
			seq = line;
			getline( R2t, line );
			info = line;
			getline( R2t, line );
			qual = line;
			original_data_r2_trim[read_id[0]] = seq + "\n" + info + "\n" + qual;
		 }
		 R1t.close();
		 R2t.close();
		
		debug_message("Loading fastq ... done");


		if (v_map_type == "paired") {
		   for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		   {
			   if (*i == "") {continue;}

			   string gene = *i;
			   
			   v_message = "Making fastq for " + *i + " ...";
			   screen_message (screen_size, 0, v_message, 2, v_quiet);
			   
			   string sort = v_output + v_sample + "sorted_" + *i + "_R1.fastq";
			   
			   debug_message("Loading sorted fastq ... start");
			   map <string,int> ids;
			   ifstream idsrec( sort.c_str());
			   for( std::string line; getline( idsrec, line ); )
			   {
				   string id = line;
				   getline( R1t, line );
				   string seq = line;
				   getline( R1t, line );
				   string info = line;
				   getline( R1t, line );
				   string qual = line;
				   
				   vector <string> read_id;
				   boost::split(read_id,id,boost::is_any_of(" "));
				   ids[read_id[0]] = 1;
			   }
			   idsrec.close();
			   debug_message("Loading sorted fastq ... end");
	  

			   int size = gene_opt_end[gene] - gene_opt_start[gene];
			   int downS = (downsampling * size) / read_mean_size;
			   int downS_counter = 0;
			   debug_message("Size parameters done");
			   

			   string v_out_R1 = v_output + v_sample + *i + "_R1.fastq";
			   ofstream OUT_R1;
			   OUT_R1.open (v_out_R1.c_str());
			   
			   string v_out_R2 = v_output + v_sample + *i + "_R2.fastq";
			   ofstream OUT_R2;
			   OUT_R2.open (v_out_R2.c_str());

			   string v_out_clean_R1 = v_output + v_sample + *i + ".trim.R1.fastq";
			   ofstream OUT_clean_R1;
			   OUT_clean_R1.open (v_out_clean_R1.c_str());

			   string v_out_clean_R2 = v_output + v_sample + *i + ".trim.R2.fastq";
			   ofstream OUT_clean_R2;
			   OUT_clean_R2.open (v_out_clean_R2.c_str());

			   debug_message("Writting fastq start");

			   for (auto & id : ids)
			   {
				   
				   	vector <string> data_split_r1;
				   	boost::split(data_split_r1,original_data_r1[id.first],boost::is_any_of("\n"));

				   	pair <string,string> key = make_pair (gene,id.first.substr(1));
				   	if (sequence_address.find(key) == sequence_address.end()) {continue;}
	   
				   	vector <string> data_split_r1_trim;
				   	boost::split(data_split_r1_trim,original_data_r1_trim[id.first],boost::is_any_of("\n"));
	   
					vector <string> data_split_r2;
					boost::split(data_split_r2,original_data_r2[id.first],boost::is_any_of("\n"));
					
					vector <string> data_split_r2_trim;
					boost::split(data_split_r2_trim,original_data_r2_trim[id.first],boost::is_any_of("\n"));
				   
				   

				   	OUT_R1 << data_split_r1[0] << endl;
				   	OUT_R1 << data_split_r1[1] << endl;
				   	OUT_R1 << data_split_r1[2] << endl;
				   	OUT_R1 << data_split_r1[3] << endl;
				   	OUT_R2 << data_split_r2[0] << endl;
				   	OUT_R2 << data_split_r2[1] << endl;
				   	OUT_R2 << data_split_r2[2] << endl;
				   	OUT_R2 << data_split_r2[3] << endl;

				   if (downS_counter < downS) {
							   OUT_clean_R1 << id.first + " 1:trim" << endl;
							   OUT_clean_R1 << data_split_r1_trim[0] << endl;
							   OUT_clean_R1 << data_split_r1_trim[1] << endl;
							   OUT_clean_R1 << data_split_r1_trim[2] << endl;
							   OUT_clean_R2 << id.first + " 2:trim" << endl;
							   OUT_clean_R2 << data_split_r2_trim[0] << endl;
							   OUT_clean_R2 << data_split_r2_trim[1] << endl;
							   OUT_clean_R2 << data_split_r2_trim[2] << endl;
				   }
					downS_counter++;
					continue;
			   }
			   debug_message("Writting fastq end");
			   OUT_R1.close();
			   OUT_R2.close();
			   OUT_clean_R1.close();
			   OUT_clean_R2.close();
		   }
		}

		
		if (v_map_type == "single") {
			for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
			{
				if (*i == "") {continue;}

				string gene = *i;
				
				v_message = "Making fastq for " + *i + " ...";
				screen_message (screen_size, 0, v_message, 2, v_quiet);

				string sort = v_output + v_sample + "sorted_" + *i + "_R0.fastq";
				
				map <string,int> ids;
				ifstream idsrec( sort.c_str());
				for( std::string line; getline( idsrec, line ); )
				{
					string id = line;
					getline( R1t, line );
					string seq = line;
					getline( R1t, line );
					string info = line;
					getline( R1t, line );
					string qual = line;
					vector <string> read_id;
					boost::split(read_id,id,boost::is_any_of(" "));
					ids[read_id[0]] = 1;
				}
				idsrec.close();
				
				
				
				

				int size = gene_opt_end[gene] - gene_opt_start[gene];
				int downS = (downsampling * size) / read_mean_size;
				int downS_counter = 0;

				
				string v_out_R1 = v_output + v_sample + *i + "_R0.fastq";
				ofstream OUT_R1;
				OUT_R1.open (v_out_R1.c_str());
				
				string v_out_singlet = v_output + v_sample + *i + ".trim.R0.fastq";
				ofstream OUT_singlet;
				OUT_singlet.open (v_out_singlet.c_str());
				
				for (auto & id : ids)
				{
					vector <string> data_split_r1;
					boost::split(data_split_r1,original_data_r1[id.first],boost::is_any_of("\n"));
					
					pair <string,string> key = make_pair (gene,id.first.substr(1));
					if (sequence_address.find(key) == sequence_address.end()) {continue;}
		
					vector <string> data_split_r1_trim;
					boost::split(data_split_r1_trim,original_data_r1_trim[id.first],boost::is_any_of("\n"));
	  
	 
					OUT_R1 << data_split_r1[0] << endl;
					OUT_R1 << data_split_r1[1] << endl;
					OUT_R1 << data_split_r1[2] << endl;
					OUT_R1 << data_split_r1[3] << endl;

					if (downS_counter < downS) {
						OUT_singlet << id.first << " 1:trim" << endl;
						OUT_singlet << data_split_r1_trim[0] << endl;
						OUT_singlet << data_split_r1_trim[1] << endl;
						OUT_singlet << data_split_r1_trim[2] << endl;
					}
					downS_counter++;
					continue;
				}
				OUT_R1.close();
				OUT_singlet.close();
			}
		}

	   
		v_message = "Updating fastq: done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
		
	}

	debug_message ("Updating fastq done, or skipped!");


		map <pair<string,string>,int> perfect_match;
		string v_add = v_output + v_sample_sub + ".addressing_table.txt";
		ifstream table (v_add.c_str());
		vector <string> head;
		for( std::string line; getline( table, line ); )
		{
			if (line == "") {continue;}
			
			if (line.find("Read\t") != std::string::npos) 			
			{
				boost::split(head,line,boost::is_any_of("\t"));
				continue;
			}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));

			for (int a = 1; a < data.size(); a++)
			{
				if ((data[a] == "1") || (data[a] == "1,1"))
				{
					pair <string,string> key = make_pair(head[a],data[0]);
					perfect_match[key] = 1;
				}
			}
		}
		table.close();


		debug_message ("Perfect match done!");
 
 
 









    
        // Final mapping

	map <pair<string,string>,string> mapped_data;
	map <string,int> mapped_reads;
	
	for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
	{
		
		if (*i == "") {continue;}

		v_message = "Mapping " + *i + " ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);
		
		string v_tag_sub = v_sample.substr(0, v_sample.size()-1);
		string v_reference = "";
		v_reference = "'" + v_db + "/reference/dna/" + *i + ".mmi'";
		boost::replace_all(v_reference, "\\ ", " ");

		string in0 = v_output + v_sample + *i + "_R0.fastq";
		string in1 = v_output + v_sample + *i + "_R1.fastq";
		string in2 = v_output + v_sample + *i + "_R2.fastq";
		string v_sam1 = v_output + v_sample + *i + ".tmp.sam";
		string v_log = v_output + "log/" + v_sample + *i + ".map.log";
			 

		if (v_rna == 0)  {     
			if ((v_map_type == "paired") && (v_nanopore == 0)) {
				v_command = v_minimap + " -xsr -B 2 -a -t " + v_threads + " -R '@RG\\tID:" + v_tag_sub + "\\tLB:" + v_tag_sub + "\\tSM:" + v_tag_sub + "\\tPL:illumina\\tPU:" + v_tag_sub + "' -o " + v_sam1 + " " + v_reference + " " + in1 + " " + in2 + " 2>" + v_log;
				
				if (*i == "HLA-DRB5") 
				{
					v_command = v_minimap + " -xsr -B 2 -O 2,12 -a -t " + v_threads + " -R '@RG\\tID:" + v_tag_sub + "\\tLB:" + v_tag_sub + "\\tSM:" + v_tag_sub + "\\tPL:illumina\\tPU:" + v_tag_sub + "' -o " + v_sam1 + " " + v_reference + " " + in1 + " " + in2 + " 2>" + v_log;
				}
				
				if (*i == "HLA-H") 
				{
					v_command = v_minimap + " -xsr -B 2 -O 2,12 -a -t " + v_threads + " -R '@RG\\tID:" + v_tag_sub + "\\tLB:" + v_tag_sub + "\\tSM:" + v_tag_sub + "\\tPL:illumina\\tPU:" + v_tag_sub + "' -o " + v_sam1 + " " + v_reference + " " + in1 + " " + in2 + " 2>" + v_log;
				}
				
				
				if (*i == "HLA-DQB1") 
				{
					v_reference = "'" + v_db + "/reference/dna/" + *i + ".fasta'";
					v_command = v_bwa + " mem -B 2 -O 2,2 -t " + v_threads + " -R '@RG\\tID:" + v_tag_sub + "\\tLB:" + v_tag_sub + "\\tSM:" + v_tag_sub + "\\tPL:illumina\\tPU:" + v_tag_sub + "' -o " + v_sam1 + " " + v_reference + " " + in1 + " " + in2 + " 2>" + v_log;
				}

			}
			if ((v_map_type == "single") && (v_nanopore == 0)) {
				v_command = v_minimap + " -xsr -B 2 -a -t " + v_threads + " -R '@RG\\tID:" + v_tag_sub + "\\tLB:" + v_tag_sub + "\\tSM:" + v_tag_sub + "\\tPL:illumina\\tPU:" + v_tag_sub + "' -o " + v_sam1 + " " + v_reference + " " + in0 + " 2>" + v_log;
			}
			if ((v_map_type == "single") && (v_nanopore == 1)) {
				v_command = v_minimap + " -a -y -Y -t " + v_threads + " -x map-ont -A 1 -B 2 -O 2,12 -R '@RG\\tID:" + v_tag_sub + "\\tLB:" + v_tag_sub + "\\tSM:" + v_tag_sub + "\\tPU:" + v_tag_sub + "' -o " + v_sam1 + " " + v_reference + " " + in0  + " 2>" + v_log;
			}
			system (v_command.c_str());
		}
		
		if (v_rna == 1) {
			string prefix = v_output + "/rnaseq_map/" + *i;
			v_system_out = GetStdoutFromCommand(v_command);
			
            string mnmax = "70";
            string readLmax = "1";
            string mismatchN = "999";
            string seed = "60";
			
			if (*i == "HLA-G") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}				

			if (*i == "HLA-E") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}
				
			if (*i == "HLA-F") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}
			
			if (*i == "HLA-DMA") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "10";
                seed = "50";
			}

			if (*i == "HLA-DMB") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "10";
                seed = "50";
			}
			
			if (*i == "HLA-DOA") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "10";
                seed = "50";
			}				

			if (*i == "HLA-DOB") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "10";
                seed = "50";
			}
			
			if (*i == "MICA") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "10";
                seed = "50";
			}
			
			if (*i == "MICB") {
				mnmax = "30";
                readLmax = "0.1";
                mismatchN = "10";
                seed = "50";
			}
			
			if (*i == "TAP1") {
				mnmax = "50";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}

			if (*i == "TAP2") {
				mnmax = "50";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}

			if (*i == "HLA-H") {
				mnmax = "50";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}
			
			if (*i == "HLA-DRA") {
				mnmax = "50";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}
			
			if (*i == "HLA-DPA1") {
				mnmax = "50";
                readLmax = "0.1";
                mismatchN = "999";
                seed = "50";
			}
			
			if (v_map_type == "paired") {
				v_command = v_star + " --runThreadN " + v_threads + " --outFileNamePrefix " + prefix + " --seedPerWindowNmax " + seed + " --outFilterMismatchNmax " + mismatchN + " --outFilterMultimapNmax " + mnmax + " --outFilterMismatchNoverReadLmax " + readLmax + " --outFilterMismatchNoverReadLmax 0.1 --outSAMunmapped Within --genomeDir " + v_db + "/reference/rna/" + *i + " --readFilesIn " + in1 + " " + in2 + " >" + v_log;
			}
			if (v_map_type == "single") {
				v_command = v_star + " --runThreadN " + v_threads + " --outFileNamePrefix " + prefix + " --seedPerWindowNmax " + seed + " --outFilterMismatchNmax " + mismatchN + " --outFilterMultimapNmax " + mnmax + " --outFilterMismatchNoverReadLmax " + readLmax + " --outSAMunmapped Within --genomeDir " + v_db + "/reference/rna/" + *i + " --readFilesIn " + in0 + " >" + v_log;
			}
			v_system_out = GetStdoutFromCommand(v_command);
			
			v_sam1 = prefix + "Aligned.out.sam";
		}
		


		ifstream sam (v_sam1.c_str());
		for( std::string line; getline( sam, line ); )
		{
			if (line == "") {continue;}
			vector<string> sam_line;
			boost::split(sam_line,line,boost::is_any_of("\t"));
			string read = sam_line[0]; 
			if (sam_line[0].substr(0,1) == "@"){continue;}
			if (sam_line[1] == "*") {continue;}
			if (stoi(sam_line[1]) > 256) {continue;}
			pair <string,string> key = make_pair(*i,read);
			mapped_data[key].append(line + "\n");
			mapped_reads[read]++;
		}
		sam.close();
	}

	v_message = "Mapping ... merging new alignments ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);
	
	string v_sam_unique = v_output + v_sample_sub + ".unique.sam";
	string v_sam_adjusted = v_output + v_sample_sub + ".adjusted.sam";
	ofstream sam_adjusted;
	sam_adjusted.open (v_sam_adjusted.c_str());
	ofstream sam_unique;
	sam_unique.open (v_sam_unique.c_str());
	
	string rgline = "@RG\tID:" + v_sample_sub + "\tLB:" + v_sample_sub + "\tSM:" + v_sample_sub + "\tPU:" + v_sample_sub;
	
	string sqline = "";
	for (auto item : list_of_chrs)
	{
		sqline.append("@SQ\tSN:" + item.first + "\tLN:" + item.second + "\n");
	}
	sam_unique << sqline;
	sam_adjusted << sqline;
	sam_unique << rgline << endl;
	sam_adjusted << rgline << endl;
	
	string modeco = "whole-genome or amplicon data";
	if (v_rna == 1) {modeco = "RNAseq data";}
	if (v_nanopore == 1) {modeco = "Nanopore data";}
	if (v_exome == 1) {modeco = "Exome data";}
	
	string coline = "@CO\tProduced by " + Program_name + ", version " + Program_version + ", " + modeco;
	sam_unique << coline << endl;
	sam_adjusted << coline << endl;
	
	debug_message("Sam file: new head done.");

	
	for (auto item : mapped_data)
	{
		string gene = item.first.first;
		string read = item.first.second;
		string line = item.second;
		
		vector <string> lines;
		boost::split(lines,line,boost::is_any_of("\n"));
		
		string chr = chr_hg38[gene];
		int correct = (gene_opt_start[gene] - 500) - 1;
		
		for (auto value : lines)
		{
			if (value == "") {continue;}
			vector <string> data;
			boost::split(data,value,boost::is_any_of("\t"));
			
			string seq = data[9];
			string qual = data[10];
			
			if (seq != "*") {
				for (int a = 0; a < qual.length(); a++)
				{
					string chqual = qual.substr(a,1);
					double chr_phred = double(phred(qual.at(a)));
					double P = pow(double(10),(chr_phred / double(-10)));
					if (P >= 0.1) {qual.replace(a,1,"!");} //reducing quality, forcing freebayes to ignore it
				}
				data[9] = seq;
			}
			
			if (data[2] != "*") {data[2] = chr;}
			if (data[3] != "*") {
				int newvalue = stoi(data[3]) + correct;
				data[3] = to_string(newvalue);
			}
			
			if (v_map_type == "paired") {
				if (data[7] != "*") {
					int newvalue = stoi(data[7]) + correct;
					data[7] = to_string(newvalue);
				}
			}
			
			pair <string,string> key = make_pair(gene,read);
			pair <string,string> other = make_pair("others",read);
			int perfect = 0;
			if ((perfect_match.find(key) != perfect_match.end()) && (perfect_match.find(other) == perfect_match.end())) {perfect = 1;}




			
			if (mapped_reads[read] > 2)
			{
				if (data[1] != "*") {
					if (stoi(data[1]) < 200) {
						int newvalue = stoi(data[1]) + 256;
						data[1] = to_string(newvalue);
					}
				}
			}

			

			if (v_nanopore == 0) {
				string txtlistoftargets = address_list_r1[read].substr(1);
				vector <string> listoftargets;
				boost::split(listoftargets,txtlistoftargets,boost::is_any_of(","));
				if (listoftargets.size() > 1)
				{
					if (stoi(data[1]) < 200) {
						int newvalue = stoi(data[1]) + 256;
						data[1] = to_string(newvalue);
					}
				}
			}
			
			if (v_nanopore == 1) {
				string txtlistoftargets = address_list_long[read];
				vector <string> listoftargets;
				boost::split(listoftargets,txtlistoftargets,boost::is_any_of(","));
				if (listoftargets.size() > 1)
				{
					if (stoi(data[1]) < 200) {
						int newvalue = stoi(data[1]) + 256;
						data[1] = to_string(newvalue);
					}
				}
			}
		
			string newline = data[0];
			for (int a = 1; a < data.size(); a++) {newline.append("\t" + data[a]);}

			sam_adjusted << newline << endl;
			
			if (mapped_reads[read] <= 2)
			{
				sam_unique << newline << endl;
			}
			
		}
	}
	sam_adjusted.close();
	sam_unique.close();
	
	debug_message("Sam file: file done.");
	
	string v_bam_unique = v_output + v_sample_sub + ".unique.bam";
	string v_bam_adjusted = v_output + v_sample_sub + ".adjusted.bam";
	v_command = v_samtools + " sort -@ " + v_threads + " -o " + v_bam_unique + " " + v_sam_unique;
	v_system_out = GetStdoutFromCommand(v_command);
	v_command = v_samtools + " sort -@ " + v_threads + " -o " + v_bam_adjusted + " " + v_sam_adjusted;
	v_system_out = GetStdoutFromCommand(v_command);
	v_command = v_samtools + " index -@ " + v_threads + " " + v_bam_unique;
	v_system_out = GetStdoutFromCommand(v_command);
	v_command = v_samtools + " index -@ " + v_threads + " " + v_bam_adjusted;
	v_system_out = GetStdoutFromCommand(v_command);
	
	
	string outreads = v_output + v_sample_sub + ".list_of_reads.txt";
	ofstream outread;
	outread.open (outreads.c_str());
	for (auto item : mapped_reads)
	{
		outread << item.first << endl;
	}
	outread.close();
	

	v_message = "Mapping: done";
	screen_message (screen_size, 0, v_message, 1, v_quiet);
	
	if ((v_indel_realign == 1) && (v_nanopore == 0))
	{
		
		v_message = "Realigning InDels ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);

		string v_bam_unique_realign = v_output + v_sample_sub + ".unique.indel_realign.bam";
		string v_bam_adjusted_realign = v_output + v_sample_sub + ".adjusted.indel_realign.bam";
		string bed = v_db + "/reference/indels_to_realign.bed";
		string ref = v_db + "/reference/hg38/hg38_sub.fasta";
		
//		std::setlocale(LC_ALL, "");
		setenv("LC_ALL", "C" , 1);
		string cmd = "export LC_ALL=C & " + v_abra + " --in " + v_bam_adjusted + " --out " + v_bam_adjusted_realign + " --targets " + bed + " --ref " + ref + " --threads " + v_threads;
		string out = GetStdoutFromCommand(cmd.c_str());
		
		if (! fileExists(v_bam_adjusted_realign))
		{
			v_message = "Realigning InDels ... failed";
			screen_message (screen_size, 0, v_message, 1, v_quiet);
			v_message = "Warning: you should try using 'export LC_ALL=C' before running hla-mapper";
			screen_message (screen_size, 0, v_message, 1, v_quiet);
	 
		}
		
		if (fileExists(v_bam_adjusted_realign))
		{

			cmd = v_samtools + " index " + v_bam_adjusted_realign;
			out = GetStdoutFromCommand(cmd.c_str());
		}
		
		cmd = v_abra + " --in " + v_bam_unique + " --out " + v_bam_unique_realign + " --targets " + bed + " --ref " + ref + " --threads " + v_threads;
		out = GetStdoutFromCommand(cmd.c_str());
		cmd = v_samtools + " index " + v_bam_unique_realign;
		out = GetStdoutFromCommand(cmd.c_str());

		v_message = "Realigning InDels ... done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);

	}

	if ((((v_mhc == 1) && (v_bam != "")) || ((v_chr6 == 1) && (v_bam != ""))) || ((v_full == 1) && (v_bam != "")))
	{
		if (v_mhc == 1) { v_message = "Merging new alignments with the MHC region ...";}
		if (v_chr6 == 1) { v_message = "Merging new alignments with chr6 ...";}
		if (v_full == 1) { v_message = "Merging new alignments with the full BAM ...";}
		screen_message (screen_size, 0, v_message, 2, v_quiet);
		
		
		string bamoutfile = "";
		if (v_mhc == 1) {bamoutfile = v_output + v_sample_sub + ".MHC.adjusted.bam";}
		if (v_chr6 == 1) {bamoutfile = v_output + v_sample_sub + ".chr6.adjusted.bam";}
		if (v_full == 1) {bamoutfile = v_output + v_sample_sub + ".full.adjusted.bam";}
		
		
		if (v_chr6 == 1)
		{
			string v_bed = "'" + v_db + "/bed/full.bed'";
			string samout = v_output + v_sample + "hg38.chr6.bam";
		    v_command = v_samtools + " view -hb -@ " + v_threads + " -ML " + v_bed + " -o /dev/null -U " + samout + " -N " + v_output + v_sample_sub + ".list_of_reads.txt " + v_bam;
			v_system_out = GetStdoutFromCommand(v_command);
			string samoutrep = v_output + v_sample + "hg38.chr6.replaced.bam";
			v_command = v_samtools + " addreplacerg -@ " + v_threads + " -O BAM -m overwrite_all -r \"ID:" + v_sample_sub + "\\tLB:" + v_sample_sub + "\\tSM:" + v_sample_sub + "\\tPU:" + v_sample_sub + "\" -o " + samoutrep + " " + samout;
			v_system_out = GetStdoutFromCommand(v_command);
			v_command = v_samtools + " merge -@ " + v_threads + " " + bamoutfile + " " + samoutrep + " " + v_bam_adjusted;
			v_system_out = GetStdoutFromCommand(v_command);
			v_command = v_samtools + " index -@ " + v_threads + " " + bamoutfile;
			v_system_out = GetStdoutFromCommand(v_command);
		}

		if (v_full == 1)
		{
			string samout = v_output + v_sample + "full.bam";
		    v_command = v_samtools + " view -hb -@ " + v_threads + " -o /dev/null -U " + samout + " -N " + v_output + v_sample_sub + ".list_of_reads.txt " + v_bam;
			v_system_out = GetStdoutFromCommand(v_command);
			string samoutrep = v_output + v_sample + "hg38.full.replaced.bam";
			v_command = v_samtools + " addreplacerg -@ " + v_threads + " -O BAM -m overwrite_all -r \"ID:" + v_sample_sub + "\\tLB:" + v_sample_sub + "\\tSM:" + v_sample_sub + "\\tPU:" + v_sample_sub + "\" -o " + samoutrep + " " + samout;
			v_system_out = GetStdoutFromCommand(v_command);
			v_command = v_samtools + " merge -@ " + v_threads + " " + bamoutfile + " " + samoutrep + " " + v_bam_adjusted;
			v_system_out = GetStdoutFromCommand(v_command);
			v_command = v_samtools + " index -@ " + v_threads + " " + bamoutfile;
			v_system_out = GetStdoutFromCommand(v_command);
		}
		
		if (v_mhc == 1)
		{
			string v_bed = "'" + v_db + "/bed/select_dna.bed'";
			string samout = v_output + v_sample + "hg38.mhc.bam";
		    v_command = v_samtools + " view -h -@ " + v_threads + " -ML " + v_bed + " -o /dev/null -U " + samout + " -N " + v_output + v_sample_sub + ".list_of_reads.txt " + v_bam;
			v_system_out = GetStdoutFromCommand(v_command);
			string samoutrep = v_output + v_sample + "hg38.mhc.replaced.bam";
			v_command = v_samtools + " addreplacerg -@ " + v_threads + " -O BAM -m overwrite_all -r \"ID:" + v_sample_sub + "\\tLB:" + v_sample_sub + "\\tSM:" + v_sample_sub + "\\tPU:" + v_sample_sub + "\" -o " + samoutrep + " " + samout;
			v_system_out = GetStdoutFromCommand(v_command);
			v_command = v_samtools + " merge -@ " + v_threads + " " + bamoutfile + " " + samoutrep + " " + v_bam_adjusted;
			v_system_out = GetStdoutFromCommand(v_command);
			v_command = v_samtools + " index -@ " + v_threads + " " + bamoutfile;
			v_system_out = GetStdoutFromCommand(v_command);
		}
		
	}
	

    v_message = "Cleaning temporary files ... ";
    screen_message (screen_size, 0, v_message, 2, v_quiet);
    
    removefile(v_output + v_sample + "hg38.region.sam",v_debug);
    removefile(v_output + v_sample + "hg38.sam",v_debug);
    removefile(v_output + v_sample + "hg38.unmapped.sam",v_debug);
    removefile(v_output + v_sample + "hg38.chr6.sam",v_debug);
    removefile(v_output + v_sample + "full.sam",v_debug);
    removefile(v_output + v_sample_sub + ".adjusted.sam",v_debug);
    removefile(v_output + v_sample_sub + ".unique.sam",v_debug);
    removefile(v_output + v_sample_sub + ".MHC.adjusted.sam",v_debug);
    removefile(v_output + v_sample_sub + ".chr6.adjusted.sam",v_debug);
    removefile(v_output + v_sample_sub + ".full.adjusted.sam",v_debug);
    removefile(v_output + v_sample_sub + ".MHC.adjusted.tmp.sam",v_debug);
    removefile(v_output + v_sample_sub + ".chr6.adjusted.tmp.sam",v_debug);
    removefile(v_output + v_sample_sub + ".full.adjusted.tmp.sam",v_debug);
    removefile(v_output + v_sample + "read_names.txt",v_debug);

    removefile(v_output + v_sample + "R0.fastq",v_debug);
    removefile(v_output + v_sample + "R1.fastq",v_debug);
    removefile(v_output + v_sample + "R2.fastq",v_debug);
    removefile(v_output + v_sample + "selected.trim.R0.fastq",v_debug);
    removefile(v_output + v_sample + "selected.trim.R1.fastq",v_debug);
    removefile(v_output + v_sample + "selected.trim.R2.fastq",v_debug);
    removefile(v_output + v_sample + "mapped_r0.tmp.fq",v_debug);
    removefile(v_output + v_sample + "mapped_r1.tmp.fq",v_debug);
    removefile(v_output + v_sample + "mapped_r2.tmp.fq",v_debug);
    removefile(v_output + v_sample + "unmapped_r0.tmp.fq",v_debug);
    removefile(v_output + v_sample + "unmapped_r1.tmp.fq",v_debug);
    removefile(v_output + v_sample + "unmapped_r2.tmp.fq",v_debug);
	

    removefile(v_output + v_sample + "hg38.chr6.replaced.bam",v_debug);
    removefile(v_output + v_sample + "hg38.chr6.bam",v_debug);
    removefile(v_output + v_sample + "hg38.mhc.replaced.bam",v_debug);
    removefile(v_output + v_sample + "hg38.mhc.bam",v_debug);
    removefile(v_output + v_sample + "full.bam",v_debug);
    removefile(v_output + v_sample + "hg38.full.replaced.bam",v_debug);
	


    
    if (v_map_type == "paired") {
        v_command = "gzip -f " + v_output + v_sample_sub + "_selected.R1.fastq";
        v_system_out = GetStdoutFromCommand(v_command);
        v_command = "gzip -f " + v_output + v_sample_sub + "_selected.R2.fastq";
        v_system_out = GetStdoutFromCommand(v_command);
    }
    if (v_map_type == "single") {
        v_command = "gzip -f " + v_output + v_sample_sub + "_selected.R0.fastq";
        v_system_out = GetStdoutFromCommand(v_command);
    }
    
    v_command = "gzip -f " + v_output + v_sample_sub + ".addressing_table.txt";
    v_system_out = GetStdoutFromCommand(v_command);

    v_command = "gzip -f " + v_output + v_sample_sub + ".list_of_reads.txt";
    v_system_out = GetStdoutFromCommand(v_command);

    
    
    for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
    {
        
        if (*i == "") {continue;}
        removefile(v_output + v_sample + "sorted_" + *i + "_R1.fastq",v_debug);
        removefile(v_output + v_sample + "sorted_" + *i + "_R2.fastq",v_debug);
        removefile(v_output + v_sample + "sorted_" + *i + "_R0.fastq",v_debug);
        removefile(v_output + v_sample + *i + ".unique.sam",v_debug);
        removefile(v_output + v_sample + *i + ".adjusted.sam",v_debug);
        removefile(v_output + v_sample + *i + ".tmp.sam",v_debug);
        removefile(v_output + v_sample + *i + ".trim.R1.fastq",v_debug);
        removefile(v_output + v_sample + *i + ".trim.R2.fastq",v_debug);
        removefile(v_output + v_sample + *i + ".trim.R0.fastq",v_debug);
        removefile(v_output + "/references/" + *i + ".sam",v_debug);
		
		if (v_nanopore == 1) {
			removefile(v_output + v_sample + *i + ".tmp.fq",v_debug);
		}
		
/*
        if (v_rna == 1)
        {
            removefile(v_output + v_sample + *i + ".Log.out",v_debug);
            removefile(v_output + v_sample + *i + ".Log.final.out",v_debug);
            removefile(v_output + v_sample + *i + ".Log.progress.out",v_debug);
            removefile(v_output + v_sample + *i + ".SJ.out.tab",v_debug);
            removefile(v_output + v_sample + *i + ".Aligned.out.sam",v_debug);
        }
*/

        v_command = "gzip -f " + v_output + v_sample + *i + "_R1.fastq";
        v_system_out = GetStdoutFromCommand(v_command);
        v_command = "gzip -f " + v_output + v_sample + *i + "_R2.fastq";
        v_system_out = GetStdoutFromCommand(v_command);
        v_command = "gzip -f " + v_output + v_sample + *i + "_R0.fastq";
        v_system_out = GetStdoutFromCommand(v_command);

    }
    
    
    v_message = "Cleaning temporary files: done";
    screen_message (screen_size, 0, v_message, 2, v_quiet);
	
	if (v_call_genotype == 1)
	{
		v_output = original_output;
		main_genotype();
	}

	
    general_log.close();
    int quiet_mem = v_quiet;
    
	
}

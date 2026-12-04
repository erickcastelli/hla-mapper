//  hla-mapper
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br
// Contributions from code on the web


#include <iostream>
#include <map>
#include <vector>
#include <fstream>
#include <mutex>
#include <filesystem>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <sys/stat.h>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>

#include "functions.hpp"
#include "external.hpp"
#include "ThreadPool.hpp"

string v_ref_snps;
string v_resources_snps;
mutex mtx_snps;

namespace fs = filesystem;
using namespace std;


std::string toLower(const std::string& s) {
    std::string result = s;
    std::transform(result.begin(), result.end(), result.begin(), ::tolower);
    return result;
}

bool wordExistsInFile(const std::string& filepath,
                      const std::string& word,
                      bool caseSensitive = true) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        std::cerr << "Error: could not open file: " << filepath << "\n";
        return false;
    }

    std::string token;
    while (file >> token) {
        token.erase(0, token.find_first_not_of(".,;:!?\"'()[]{}-"));
        size_t last = token.find_last_not_of(".,;:!?\"'()[]{}-");
        if (last != std::string::npos)
            token = token.substr(0, last + 1);

        if (caseSensitive) {
            if (token == word) return true;
        } else {
            if (toLower(token) == toLower(word)) return true;
        }
    }
    return false;
}


void main_snp() {
  

    int v_check = 0;
    if (v_output != "") {v_check = 1;}
 
    if (((v_db == "") || (v_check == 0)))
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Program:   " + Program_name + "::snp";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Version:   " + Program_version + ", " + Program_date;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        help_message (screen_size, 0,   "Goal:      Generate multi-sample VCF files for SNP and InDel analysis.", 1, v_quiet);
        help_message (screen_size, 0,   "           Performs joint variant calling across all samples within", 1, v_quiet);
        help_message (screen_size, 0,   "           the MHC or chromosome 6 regions, producing standardized", 1, v_quiet);
        help_message (screen_size, 0,   "           VCF output for downstream population genetics and GWAS", 1, v_quiet);
        help_message (screen_size, 0,   "           analyses independent of HLA allele assignment.", 1, v_quiet);
        help_message (screen_size, 0,   "", 1, v_quiet);  
        
        v_message = "Usage:     hla-mapper snp -output output_folder --mhc <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Usage:     hla-mapper snp --help";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "Input options:", 1, v_quiet);
        screen_message (screen_size, 2, "-output [STRING]    Output directory (same as used with hla-mapper map)", 1, v_quiet);
        help_message (screen_size, 2,   "                    Directory containing mapped data from previous", 1, v_quiet);
        help_message (screen_size, 2,   "                    hla-mapper map run. The function will automatically", 1, v_quiet);
        help_message (screen_size, 2,   "                    locate the /map subdirectory within this path and", 1, v_quiet);
        help_message (screen_size, 2,   "                    process all BAM files found within this directory.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
        screen_message (screen_size, 2, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "General options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-threads [INTEGER]  Number of processing threads [" + v_threads + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                    hla-mapper auto-detects available CPU cores and", 1, v_quiet);
        help_message (screen_size, 2,   "                    assigns half (maximum " + to_string(maxthreads) + " threads per run).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        screen_message (screen_size, 2, "-split   [INTEGER]  Segment size for parallel processing [default: " + to_string(v_split) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                    Target region is divided into chunks of this size (bases)", 1, v_quiet);
        help_message (screen_size, 2,   "                    for parallel processing across multiple CPU cores.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        screen_message (screen_size, 2, "-bed     [STRING]   BED file defining target regions for variant calling", 1, v_quiet);
        help_message (screen_size, 2,   "                    Restricts variant calling to genomic regions specified", 1, v_quiet);
        help_message (screen_size, 2,   "                    in the provided BED file format.", 1, v_quiet);
        help_message (screen_size, 2,   "                    Only available when using FreeBayes as genotyper.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-timeout [INTEGER]  Freebayes timeout in seconds [disabled]", 1, v_quiet);
        help_message (screen_size, 2,   "                    Maximum time allowed per genomic chunk before terminating", 1, v_quiet);
        help_message (screen_size, 2,   "                    stalled freebayes processes and moving to next region.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 
        screen_message (screen_size, 2, "-vcf     [STRING]   Reference VCF file for targeted genotyping", 1, v_quiet);
        help_message (screen_size, 2,   "                    Restricts variant calling to positions present in this", 1, v_quiet);
        help_message (screen_size, 2,   "                    VCF file. Useful for genotyping known variants or ", 1, v_quiet);
        help_message (screen_size, 2,   "                    SNP array positions from WGS data.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 
        screen_message (screen_size, 2, "--skip_phasing      Skip haplotype phasing with WhatsHap", 1, v_quiet);
        help_message (screen_size, 2,   "                    Disable post-calling haplotype phasing of variants.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
 
        screen_message (screen_size, 2, "--continue          Resume interrupted analysis", 1, v_quiet);
        help_message (screen_size, 2,   "                    Restart variant calling for failed genomic chunks", 1, v_quiet);
        help_message (screen_size, 2,   "                    from the previous run and rejoin results.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--gatk              Use GATK HaplotypeCaller instead of Freebayes", 1, v_quiet);
        help_message (screen_size, 2,   "                    The default genotyper is freebayes. This flag replace", 1, v_quiet);
        help_message (screen_size, 2,   "                    the genotyper by the GATK HaplotypeCaller without ", 1, v_quiet);
        help_message (screen_size, 2,   "                    the GVCF mode.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--gvcf              Use GATK HaplotypeCaller in the GVCF mode", 1, v_quiet);
        help_message (screen_size, 2,   "                    The default genotyper is freebayes. This flag replace", 1, v_quiet);
        help_message (screen_size, 2,   "                    the genotyper by the GATK HaplotypeCaller and uses ", 1, v_quiet);
        help_message (screen_size, 2,   "                    the GVCF mode.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

		screen_message (screen_size, 2, "--join              Merge completed VCF chunks", 1, v_quiet);
        help_message (screen_size, 2,   "                    Combine successfully processed genomic chunks into", 1, v_quiet);
        help_message (screen_size, 2,   "                    final VCF, skipping any failed regions.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--help              Detailed description of each option and flag", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--quiet             Suppress verbose output", 1, v_quiet);
        help_message (screen_size, 2,   "                    Disables progress messages and verbose logging.", 1, v_quiet);


        screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "Call variants within:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--cds               Call variants within HLA coding sequences [default]", 1, v_quiet);
        help_message (screen_size, 2,   "                    Restrict variant calling to CDS regions only.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--exons             Call variants within all HLA exonic regions", 1, v_quiet);
        help_message (screen_size, 2,   "                    Include both coding and non-coding exonic sequences.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--introns           Call variants within HLA exons and introns", 1, v_quiet);
        help_message (screen_size, 2,   "                    Include exonic and intronic regions while excluding", 1, v_quiet);
        help_message (screen_size, 2,   "                    intergenic sequences.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--mhc               Call variants across the entire MHC region", 1, v_quiet);
        help_message (screen_size, 2,   "                    Analyze the complete Major Histocompatibility Complex.", 1, v_quiet);
        help_message (screen_size, 2,   "                    Requires previous map run with --mhc flag.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--chr6              Call variants across chromosome 6", 1, v_quiet);
        help_message (screen_size, 2,   "                    Analyze the entire chromosome 6 sequence.", 1, v_quiet);
        help_message (screen_size, 2,   "                    equires previous map run with --chr6 flag.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
 
        screen_message (screen_size, 0, "Sequencing platform (if different from Illumina WGS):", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--exome             Whole Exome sequencing (WES) data", 1, v_quiet);
        help_message (screen_size, 2,   "                    For Illumina whole-exome capture sequencing data.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--nanopore          Oxford Nanopore long-read data", 1, v_quiet);
        help_message (screen_size, 2,   "                    For Oxford Nanopore (ONT) R10.4.1+ long-read data.", 1, v_quiet);
        help_message (screen_size, 2,   "                    R9.4.1 and earlier chemistry versions not supported.", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);


        screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "VCF filters:", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);


        screen_message (screen_size, 2, "-alpha [INTEGER]    Minimum depth for homozygous call [" + to_string(v_alpha) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                    Minimum read depth required to support a homozygous", 1, v_quiet);
        help_message (screen_size, 2,   "                    variant. Below this threshold, introduces missing ", 1, v_quiet);
        help_message (screen_size, 2,   "                    genotype calls (e.g., 0/0 becomes 0/.) ", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-beta  [FLOAT]      Minimum allele frequency for homozygous calls [" + to_string(v_beta) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                    Minimum proportion of reads supporting the homozygous", 1, v_quiet);
        help_message (screen_size, 2,   "                    allele. Lower values suggest contamination or ", 1, v_quiet);
        help_message (screen_size, 2,   "                    sequencing artifacts, resulting in missing calls", 1, v_quiet);
        help_message (screen_size, 2,   "                    (e.g. 0/0 becomes 0/.)", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-gamma [FLOAT]      Minimum allele frequency for heterozygous calls [" + to_string(v_gamma) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                    Minimum read depth proportion required for each allele", 1, v_quiet);
        help_message (screen_size, 2,   "                    in heterozygous variants. Underrepresented alleles ", 1, v_quiet);
        help_message (screen_size, 2,   "                    below this threshold become missing", 1, v_quiet);
        help_message (screen_size, 2,   "                    (e.g., 0/1 becomes 0/. or ./1, ", 1, v_quiet);
        help_message (screen_size, 2,   "                    depending on which allele is underrepresented).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-delta [FLOAT]      Maximum proportion of missing genotypes [" + to_string(v_delta) + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                    Remove variants where more than this proportion of  ", 1, v_quiet);
        help_message (screen_size, 2,   "                    samples have missing genotype calls.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
    
        screen_message (screen_size, 0, "", 1, v_quiet);
        return;
    }

  
  
	if (v_mhc == 1) {v_cds = 0; v_exons = 0; v_intron = 0; v_chr6 = 0;}
	if (v_chr6 == 1) {v_cds = 0; v_exons = 0; v_intron = 0; v_mhc = 0;}
	if (v_intron == 1) {v_cds = 0; v_exons = 0; v_mhc = 0; v_chr6 = 0;}
	if (v_exons == 1) {v_intron = 0; v_cds = 0; v_mhc = 0; v_chr6 = 0;}
	if (v_cds == 1) {v_intron = 0; v_exons = 0; v_mhc = 0; v_chr6 = 0;}
	if (v_nanopore == 1) {
        v_message = "Attention:    for nanopore, SNPs are called within the target genes";
		v_chr6 = 0;
		v_mhc = 0;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
	}


	if (v_use_gatk)
	{
		if (! fileExists(v_gatk))
		{
			v_message = "Attention:    GATK was not detected!";
			screen_message (screen_size, 0, v_message, 1, v_quiet);
			return;
		}
	}

    int precheck = 1;
    
    debug_message("Checking database - start");

    // checking database
    string v_db_info = v_db + "/db_dna.info";
    boost::replace_all(v_db_info, "\\ ", " ");
    if (! fileExists(v_db_info))
    {
        v_message = "There is something wrong with the database.";
        cout << v_message << endl;
        warnings.push_back (v_message);
        precheck = 0;
    }

 
    ifstream file_db(v_db_info.c_str());
    int db_version_ok = 0;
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
			
			if (db_data[1] == "TAP") {v_genes = v_genes + "TAP1,TAP2,";}
			if (db_data[1] == "HLA-DM") {v_genes = v_genes + "HLA-DMA,HLA-DMB,";}
			if (db_data[1] == "HLA-DPAB1") {v_genes = v_genes + "HLA-DPA1,HLA-DPB1,";}
			
			v_genes = v_genes + db_data[1] + ",";

			vector <string> sub;
			boost::split(sub,db_data[2],boost::is_any_of(":"));
            chr_hg38[db_data[1]] = sub[0];
			string positions = sub[1];
			boost::split(sub,positions,boost::is_any_of("-"));
            gene_opt_start[db_data[1]] = stoi(sub[0]);
            gene_opt_end[db_data[1]] = stoi(sub[1]);
            chr_size_hg38[db_data[1]] = db_data[4];
            gene_adj[db_data[1]] = db_data[5];
        }
    }
    file_db.close();
    

    
    if (db_version_ok == 0) {
        v_message = "There is something wrong with the database.";
        warnings.push_back (v_message);
        precheck = 0;
    }
    
   debug_message("Checking database - done");




    debug_message("Checking output - start");
    
    if (v_output == "") {
        v_message = "You must indicate a valid output folder, same used with the 'map' function.";
        warnings.push_back (v_message);
        precheck = 0;
    }

    if ((! fileExists(v_output)) || (! fileExists(v_output + "/map")))
    {
        v_message = "You must indicate a valid output folder, same used with the 'map' function.";
        warnings.push_back (v_message);
        precheck = 0;
    }

    debug_message("Checking output - done");


    if (v_vcf != "")
	{
		if (! fileExists(v_vcf))
		{
			v_message = "The VCF file is invalid.";
			warnings.push_back (v_message);
			precheck = 0;
		}
		
		if (! fileExists(v_vcf + ".tbi"))
		{
			v_message = "The VCF file must be compressed (.gz) and indexed (.tbi).";
			warnings.push_back (v_message);
			precheck = 0;
		}
		
		if (! ends_with(v_vcf, ".gz"))
		{
			v_message = "The VCF file must be compressed (.gz) and indexed (.tbi).";
			warnings.push_back (v_message);
			precheck = 0;
			
		}
	}



    

    debug_message("Checking hg38 - start");

    v_ref_snps = v_db + "/reference/hg38/hg38_sub.fasta";
	if (v_chr6 == 1) {v_ref_snps = v_db + "/reference/hg38/chr6.fasta";}
	if (v_mhc == 1) {v_ref_snps = v_db + "/reference/hg38/chr6.fasta";}
    if (! fileExists(v_ref_snps))
    {
        v_message = "There is something wrong with this database!";
        warnings.push_back (v_message);
        precheck = 0;
    }
      debug_message("Checking hg38 - done");



  
	if (v_bed != "")
	{
		v_cds = 0;
		v_intron = 0;
		v_exons = 0;
		v_chr6 = 0;
		v_mhc = 0;
		if (! fileExists(v_bed.c_str())) {
			 v_message = "There is something wrong with this bed file!";
			warnings.push_back (v_message);
		}
	}

    if (precheck == 0){ v_db = ""; main_snp();return; }
	

    debug_message("Creating output structure - start");

    // Creating output structure
	string cmd = "mkdir " + v_output;
	GetStdoutFromCommand(cmd.c_str());
	cmd = "mkdir " + v_output + "/snps/";
	GetStdoutFromCommand(cmd.c_str());
    string v_output_adjusted = "";
	
    if (v_cds == 1)
    {
        cmd = "mkdir " + v_output + "/snps/cds/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/snps/cds/";
    }
	
	if (v_exons == 1)
    {
        cmd = "mkdir " + v_output + "/snps/exons/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/snps/exons/";
    }
    
    if (v_intron == 1)
	{
		cmd = "mkdir " + v_output + "/snps/exons_and_introns/";
		GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/snps/exons_and_introns/";
    }
	
	if (v_chr6 == 1)
	{
        cmd = "mkdir " + v_output + "/snps/chr6/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/snps/chr6/";
    }
	
	if (v_mhc == 1)
	{
        cmd = "mkdir " + v_output + "/snps/mhc/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/snps/mhc/";
    }
	
	if (v_bed != "")
	{
        cmd = "mkdir " + v_output + "/snps/bed/";
        GetStdoutFromCommand(cmd.c_str());
        v_output_adjusted = v_output + "/snps/bed/";
    }
	
	cmd = "mkdir " + v_output_adjusted + "/phasing/";
	GetStdoutFromCommand(cmd.c_str());
	cmd = "mkdir " + v_output_adjusted + "/phasing/split_vcf";
	GetStdoutFromCommand(cmd.c_str());
	cmd = "mkdir " + v_output_adjusted + "/split_vcf/";
	GetStdoutFromCommand(cmd.c_str());
	cmd = "mkdir " + v_output_adjusted + "/vcf/";
	GetStdoutFromCommand(cmd.c_str());
	cmd = "mkdir " + v_output_adjusted + "/vcf/log";
	GetStdoutFromCommand(cmd.c_str());
	cmd = "mkdir " + v_output_adjusted + "/split_vcf/log";
	GetStdoutFromCommand(cmd.c_str());

	if (v_gvcf == 1)
	{
		cmd = "mkdir " + v_output_adjusted + "/gvcf";
		GetStdoutFromCommand(cmd.c_str());
		cmd = "mkdir " + v_output_adjusted + "/gvcf/log";
		GetStdoutFromCommand(cmd.c_str());
	}

	
    v_resources_snps = v_db + "/genotype/";
    int include_sec = 0;

    debug_message("Creating output structure - done");


	int previous_sample_size = 0;
	if ((v_continue == 1) && (v_join == 0))
	{
		string logfile = v_output_adjusted + "snps.log";
		if (! fileExists(logfile)) {warnings.push_back ("You should run this task without --continue"); return;}
		ifstream log (logfile.c_str());
		for( std::string line; getline(log, line ); )
		{
			vector <string> data;
			boost::split(data,line,boost::is_any_of(":"));
			if (line == "") {continue;}
			if (line == "Config-Call:CDS") {v_cds = 1; v_intron = 0; v_exons = 0; v_bed = ""; v_mhc = 0; v_chr6 = 0;}
			if (line == "Config-Call:EXONS") {v_cds = 0; v_intron = 0; v_exons = 1; v_bed = ""; v_mhc = 0; v_chr6 = 0;}
			if (line == "Config-Call:EXONS+INTRONS") {v_cds = 0; v_intron = 1; v_exons = 0; v_bed = ""; v_mhc = 0; v_chr6 = 0;}
			if (line == "Config-Call:MHC") {v_cds = 0; v_intron = 0; v_exons = 0; v_bed = ""; v_mhc = 1; v_chr6 = 0;}
			if (line == "Config-Call:chr6") {v_cds = 0; v_intron = 0; v_exons = 0; v_bed = ""; v_mhc = 0; v_chr6 = 1;}
			if (line == "Config-Call:bed file") {v_cds = 0; v_intron = 0; v_exons = 0; v_bed = ""; v_mhc = 0; v_chr6 = 0;}
			if (data[0] == "Config-Bed") {v_bed = data[1];}

			if (line == "Config-Type:Exome") {v_exome = 1; v_nanopore = 0; v_rna = 0;}
			if (line == "Config-Type:Nanopore") {v_exome = 0; v_nanopore = 1; v_rna = 0;}

			if (data[0] == "Config-Split") {v_split = stoi(data[1]);}
			if (data[0] == "Config-Samples") {previous_sample_size = stoi(data[1]);}

			if (data[0] == "Config-Genotyper") {
				if (data[1] == "GATK") {v_use_gatk = 1; v_gvcf = 0;}
			}
			if (data[0] == "Config-Genotyper") {
				if (data[1] == "GATK-GVCF") {v_use_gatk = 1;v_gvcf = 1;}
			}
			
		}
		log.close();
	}

	string logfile = v_output_adjusted + "snps.log";
	ofstream LOGout;
	LOGout.open (logfile.c_str());




	
	if (v_cds == 1) {LOGout << "Config-Call:CDS" << endl;}
	if (v_exons == 1) {LOGout << "Config-Call:EXONS" << endl;}
	if (v_intron == 1) {LOGout << "Config-Call:EXONS+INTRONS" << endl;}
	if (v_mhc == 1) {LOGout << "Config-Call:MHC" << endl;}
	if (v_chr6 == 1) {LOGout << "Config-Call:chr6" << endl;}
	if (v_bed != "") {LOGout << "Config-Call:bed file" << endl;}
	if (v_use_gatk == 0 ) {LOGout << "Config-Genotyper:Freebayes" << endl;}
	if (v_use_gatk == 1 && v_gvcf == 0) {LOGout << "Config-Genotyper:GATK" << endl;}
	if (v_use_gatk == 1 && v_gvcf == 1) {LOGout << "Config-Genotyper:GATK-GVCF" << endl;}


	int typeseq = 0;
//	if (v_ion == 1) {LOGout << "Config-Type:Ion" << endl; typeseq = 1}
	if (v_exome == 1) {LOGout << "Config-Type:Exome" << endl; typeseq = 1;}
	if (v_nanopore == 1) {LOGout << "Config-Type:Nanopore" << endl; typeseq = 1;}
	if (typeseq == 0) {LOGout << "Config-Type:Illumina/WGS" << endl; typeseq = 1;}

	LOGout << "Config-Split:"+ to_string(v_split) << endl;
	if (v_bed != "") {LOGout << "Config-Bed:"+ v_bed << endl;}

	LOGout << "Program-name:" << Program_name << endl;
	LOGout << "Program-version:" << Program_version << endl;
	
    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "Program:   " + Program_name + "::snps";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
	
    v_message = "Version:   " + Program_version + ", " + Program_date;
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = "Cores:     using " + v_threads + " thread(s)";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
	
    v_message = "Genotyper: FreeBayes";
	if (v_use_gatk == 1) {v_message = "Genotyper: GATK HaplotypeCaller (no GVCF)";}
	if (v_gvcf == 1) {v_message = "Genotyper: GATK HaplotypeCaller (GVCF mode)";}
	screen_message (screen_size, 0, v_message, 1, v_quiet);

	if ((v_continue == 1) && (v_join == 0)) {
        v_message = "Warning:   continuing from where left off";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	
	if ((v_continue == 1) && (v_join == 1)) {
        v_message = "Warning:   joining partial VCFs ignoring the missing ones";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	
    if (v_cds == 1) {
        v_message = "Mode:      call variants within the CDS";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
    if (v_intron == 1) {
        v_message = "Mode:      call variants within exons and introns";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	if (v_exons == 1) {
        v_message = "Mode:      call variants within exons";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	if (v_mhc == 1) {
        v_message = "Mode:      call variants within the MHC";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	if (v_chr6 == 1) {
        v_message = "Mode:      call variants within chr6";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	
	if (v_bed != "") {
        v_message = "Mode:      call variants within a bed file";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
	

	
	
	   
	// Loading BAM list	
    debug_message("Loading bams - start");
	vector <string> filedb;
	map <string,string> filepaths;
	string path_map = v_output + "/map/";
    v_message = " > Loading BAM files";
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    filedb.clear();
    
    for (const auto & entry : fs::directory_iterator(path_map))
    {
        string dir_path = entry.path();
		debug_message(dir_path);
        string sample = base_name(dir_path);

        string bamadj = "";
		string test = dir_path + "/" + sample + ".adjusted.indel_realign.bam";
		if (fileExists(test)) {bamadj = test;}
		else {
			string test = dir_path + "/" + sample + ".adjusted.bam";
			if (fileExists(test)) {bamadj = test;}
		}
		if (bamadj == "") {
			cout << "     Warning: sample " << sample << " map failed. Ignoring this samples..." << endl;
			continue;
		}

		if (v_mhc == 1) {
			test = dir_path + "/" + sample + ".MHC.adjusted.bam";
			if (fileExists(test)) {bamadj = test;}
			else {
				test = dir_path + "/" + sample + ".chr6.adjusted.bam";
				if (fileExists(test)) {bamadj = test;}
			}
			if (bamadj == "") {	cout << "     Warning: sample " << sample << " has no BAM compatible with --mhc" << endl;}
		}
		
		if (v_chr6 == 1) {
			test = dir_path + "/" + sample + ".chr6.adjusted.bam";
			if (fileExists(test)) {bamadj = test;}
			else {
				cout << "     Warning: sample " << sample << " has no BAM compatible with --chr6" << endl;
			}
		}

 

        if (fileExists(bamadj))
        {
            if (! fileExists(bamadj)) {continue;}

            string cmd = v_samtools + " view -H " + bamadj;
            string head = GetStdoutFromCommand(cmd.c_str());
            int validbam = 0;
            if (head.find("hla-mapper") != std::string::npos) {validbam = 1;}
            if (validbam != 1) {continue;}
            
            cmd = v_samtools + " samples " + bamadj;
            head = GetStdoutFromCommand(cmd.c_str());
            vector <string> fields;
            string sample_id = "";
            if (head.size() != 0)
            {
                boost::split(fields,head,boost::is_any_of("\t"));
                sample_id = fields[0];
            }
            if (sample_id == "") {continue;}
			
			filepaths[sample_id] = bamadj;
		
            filedb.push_back(bamadj);
            continue;
        }

    }
    

	
	if (filedb.size() == 0)
    {
        v_message = "The list of BAM files is empty!";
        warnings.push_back (v_message);
        return;
    }

	for (auto item : filepaths)
	{
		string sample = item.first;
		string file = item.second;
		ensure_bam_is_indexed(file, " > Indexing BAM for " + sample);
	}


	
	if (previous_sample_size > 0){
		if (previous_sample_size != filedb.size())
		{
			warnings.push_back("There is a different number of samples from the previous run.");
			warnings.push_back("You should run this task without --continue.");
			LOGout << "Config-Samples:" + to_string(previous_sample_size) << endl; 
			LOGout.close();
			return;
		}
	}
	
	
    v_message = " > Processing " + to_string(filedb.size()) + " BAM files";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
	LOGout << "Config-Samples:" + to_string(filedb.size()) << endl; 
    debug_message("Loading bams - done");
	
	

 

 

    
    debug_message("Loading regions and targets - start");

	// Loading regions list
	
    v_message = " > Loading targets";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    
    vector <string> regions;

	if (((v_cds == 1) || (v_intron == 1)) || (v_exons == 1))
	{
		string typegen = "";
		if (v_cds == 1) {typegen = ".CDS.";}
		if (v_intron == 1) {typegen = ".full.";}
		if (v_exons == 1) {typegen = ".exons.";}
		
		string path_bed = v_db + "/genotype/bed";

		for (const auto & entry : fs::directory_iterator(path_bed))
		{
			if (base_name(entry.path()).substr(0,1) == ".") {continue;}

			debug_message(entry.path());
			if (base_name(entry.path()).find(typegen) != std::string::npos)
			{
				string gene = base_name(entry.path());
				boost::replace_all(gene, ".CDS.bed", "");
				boost::replace_all(gene, ".full.bed", "");
				boost::replace_all(gene, ".exons.bed", "");
				ifstream bedfile (entry.path().c_str());
				for( std::string line; getline(bedfile, line ); )
				{
					if (line == "") {continue;}
					vector <string> data;
					boost::split(data,line,boost::is_any_of("\t"));
					if (data.size() == 0) {continue;}
					string region_split = fragmentInterval(stoi(data[1]), stoi(data[2]), 500, 50, data[0]);
					
					vector <string> sub;
					boost::split(sub,region_split,boost::is_any_of("\n"));
					for (auto item: sub)
					{
						if (item == "") {continue;}
						regions.push_back(item);
					}
				
				}
				bedfile.close();
			}
		}
		debug_message("Loading targets - end");
	   
		
		if (regions.size() == 0)
		{
			v_message = " > there is no target to process. Quitting...";
			screen_message (screen_size, 0, v_message, 1, v_quiet);
			return;
		}
	}
 
 
 	if (v_bed != "")
	{
		ifstream bedfile (v_bed.c_str());
		for( std::string line; getline(bedfile, line ); )
		{
			if (line == "") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			if (data.size() == 0) {continue;}
			
			string region_split = fragmentInterval(stoi(data[1]), stoi(data[2]), 500, 50, data[0]);
			vector <string> sub;
			boost::split(sub,region_split,boost::is_any_of("\n"));
			for (auto item: sub)
			{
				if (item == "") {continue;}
				regions.push_back(item);
			}
		}
		bedfile.close();
		
		if (regions.size() == 0)
		{
			v_message = " > there is no target to process. Quitting...";
			screen_message (screen_size, 0, v_message, 1, v_quiet);
			return;
		}
	}
 
 
 	if (v_mhc == 1) 
	{
		string region_split = fragmentInterval(29700100, 33399900, v_split, 50, "chr6");
		vector <string> sub;
		boost::split(sub,region_split,boost::is_any_of("\n"));
		for (auto item: sub)
		{
			if (item == "") {continue;}
			regions.push_back(item);
		}
	}
    
	if (v_chr6 == 1) 
	{
		string region_split = fragmentInterval(1, 170805979, v_split, 50, "chr6");
		vector <string> sub;
		boost::split(sub,region_split,boost::is_any_of("\n"));
		for (auto item: sub)
		{
			if (item == "") {continue;}
			regions.push_back(item);
		}
	}
	
		
	

	map <int,string> valid_vcf_files;
	map <int,string> unvalid_vcf_files;
	string vcfout = v_output_adjusted + "/vcf/combined.vcf";

	if (v_gvcf == 0) {	
	
		v_message = " > Running freebayes ...";
		if (v_use_gatk == 1) {v_message = " > Running HaplotypeCaller ...";}
		screen_message (screen_size, 0, v_message, 2, v_quiet);
		
		
		string samplelist = v_output_adjusted + "/split_vcf/bamlist.list";
		ofstream OUT;
		OUT.open (samplelist.c_str());
		for (auto item : filedb)
		{
			OUT << item << endl;
		}
		OUT.close();
		

		
		ThreadPool pool(stoi(v_threads));
		std::vector< std::future<int> > results;
		
		int call_count = 0;
		int nregions = regions.size();
		float done = 0;
		
		
		for (auto region : regions)
		{
			call_count++;
			results.emplace_back(
				pool.enqueue([call_count,region,filedb,v_output_adjusted,samplelist,nregions,&done,&valid_vcf_files,&unvalid_vcf_files,&LOGout]
					{
						
						string current_region = region;
						string region_out = current_region;
						
						boost::replace_all(region_out, ":", ".");
						boost::replace_all(region_out, "-", ".");

						vector <string> positions;
						boost::split(positions,region_out ,boost::is_any_of("."));
						int start = stoi(positions[1]);
						
						string vcfout = v_output_adjusted + "/split_vcf/" + region_out + ".vcf";
						string gzvcf = vcfout + ".gz";
						if (v_continue == 1)
						{
							if (fileExists(gzvcf))
							{
								mtx_snps.lock();
								done++;
								float progress = (done / float(nregions))*100;
								int doneint = int(progress);
								v_message = " > Running freebayes ... " + to_string(doneint) + "%";
								if (v_use_gatk == 1) {v_message = " > Running HaplotypeCaller ... " + to_string(doneint) + "%";}
								screen_message (screen_size, 0, v_message, 2, v_quiet);
								valid_vcf_files[start] = vcfout;
								mtx_snps.unlock();
								string cmd = "tabix -p vcf " + gzvcf;
								GetStdoutFromCommand(cmd.c_str());
								return 1;
							}
						}
									
						
						if (v_join == 1) {
							unvalid_vcf_files[start] = vcfout;
							return 1;
						}
						
						string vcflog = v_output_adjusted + "/split_vcf/log/" + region_out + ".freebayes.log";
						string cmd = "";
						int runcmd = 1;
						if (v_timeout > 0) {
							if (v_vcf == "")
							{
								cmd = "timeout " + to_string(v_timeout) + " " + v_freebayes + " -f " + v_ref_snps + " " + freebayes_parameters + " -r " + current_region + " -v " + vcfout + " > " + vcflog;
							}
							if (v_vcf != "")
							{
								cmd = "timeout " + to_string(v_timeout) + " " + v_freebayes + " --variant-input " + v_vcf + " --only-use-input-alleles -f " + v_ref_snps + " " + freebayes_parameters + " -r " + current_region + " -v " + vcfout + " > " + vcflog;
							}					
						}
						if (v_timeout == 0) {
							if (v_vcf == "")
							{
								cmd = v_freebayes + " -f " + v_ref_snps + " " + freebayes_parameters + " -r " + current_region + " -v " + vcfout + " > " + vcflog;
								if (v_use_gatk == 1) {
									cmd = "cpulimit -l 100 java -Xmx8g -XX:ParallelGCThreads=1 -XX:ConcGCThreads=1 -Djava.util.concurrent.ForkJoinPool.common.parallelism=1 -jar " + v_gatk + " HaplotypeCaller --native-pair-hmm-threads 1 -R " + v_ref_snps + " " + " -L " + current_region + " -O " + vcfout + " -I " + samplelist + " > " + vcflog;
								}
							}
							if (v_vcf != "")
							{
								cmd = v_bcftools + " view -r " + current_region + " " + v_vcf + " | grep -v '^#' | wc -l";
								string out = GetStdoutFromCommand(cmd.c_str());
								if (out == "0\n") {runcmd = 0;}
								cmd = v_freebayes + " --variant-input " + v_vcf + " --only-use-input-alleles -f " + v_ref_snps + " " + freebayes_parameters + " -r " + current_region + " -v " + vcfout + " > " + vcflog;
							}
						}
						if (v_use_gatk == 0) {
							cmd.append (" -L " + samplelist);
						}
						
						debug_message(cmd);
				
						string out = "";
						if (runcmd == 1) {out = GetStdoutFromCommand(cmd.c_str());}
						
						mtx_snps.lock();
						done++;
						float progress = (done / float(nregions))*100;
						int doneint = int(progress);
						v_message = " > Running freebayes ... " + to_string(doneint) + "%";
						if (v_use_gatk == 1) {v_message = " > Running HaplotypeCaller ... " + to_string(doneint) + "%";}
						screen_message (screen_size, 0, v_message, 2, v_quiet);
						mtx_snps.unlock();
						
						if (runcmd == 1)
						{
							int failed = 0;
							if (v_use_gatk == 0){
								if (filesize(vcflog.c_str()) != 0) {failed = 1;}
								if (filesize(vcfout.c_str()) == 0) {failed = 3;}
								if (out.find("Failed") != std::string::npos) {failed = 1;}
								if (out.find("Too many") != std::string::npos) {failed = 2;}
							}
							if (v_use_gatk == 1){
	//							if (filesize(vcflog.c_str()) != 0) {failed = 1;}
								if (filesize(vcfout.c_str()) == 0) {failed = 3;}
								if (out.find("ERROR") != std::string::npos) {failed = 1;}
								if (out.find("Failed") != std::string::npos) {failed = 1;}
								if (out.find("Too many") != std::string::npos) {failed = 2;}
							}
							
							if (failed == 1) {
								mtx_snps.lock();
								cout << endl << "Freebayes or GATK failed on " + region_out << endl;
								LOGout << "Freebayes or GATK failed on " + region_out << endl;
								unvalid_vcf_files[start] = vcfout;
								mtx_snps.unlock();
		//						exit(0);
								return 1;
							}
							if (failed == 2) {
								mtx_snps.lock();
								cout << endl << "Freebayes or GATK failed because of too many files." << endl;
								cout << "You should adjust 'ulimit -n' to a higher value. Quitting..." << endl;
								LOGout << "Freebayes or GATK failed on " + region_out << endl;
								unvalid_vcf_files[start] = vcfout;
								mtx_snps.unlock();
								exit(0);
								return 1;
							}
							if (failed == 3) {
								mtx_snps.lock();
								cout << endl << "Freebayes or GATK failed on " + region_out << endl;
								LOGout << "Freebayes or GATK failed on " + region_out << endl;
								unvalid_vcf_files[start] = vcfout;
								mtx_snps.unlock();
		//						exit(0);
								return 1;
							}
							mtx_snps.lock();
							valid_vcf_files[start] = vcfout;
							mtx_snps.unlock();
							
							cmd = "bgzip -f " + vcfout;
							out = GetStdoutFromCommand(cmd.c_str());
							
							cmd = "tabix -p vcf " + vcfout + ".gz";
							out = GetStdoutFromCommand(cmd.c_str());
						}
						return 1;
					})
			);

		}

		for(auto && result: results){result.get();} // waiting for all threads
		debug_message("Freebayes - done");
		v_message = " > Running freebayes - done";
		if (v_use_gatk == 1) {v_message = " > Running HaplotypeCaller - done";}
		screen_message (screen_size, 0, v_message, 1, v_quiet);



	
	
		v_message = " > Processing VCF ..";
		screen_message (screen_size, 0, v_message, 2, v_quiet);
		
		string vcfvalid = v_output_adjusted + "/split_vcf/vcf_valid_list.txt";
		ofstream vcflist;
		vcflist.open (vcfvalid.c_str());
		for (auto item : valid_vcf_files)
		{
			vcflist << item.second << ".gz" << endl;
		}
		vcflist.close();


		string vcfunvalid = v_output_adjusted + "/split_vcf/vcf_unvalid_list.txt";
		ofstream vcflistunvalid;
		vcflistunvalid.open (vcfunvalid.c_str());
		for (auto item : unvalid_vcf_files)
		{
			vcflistunvalid << item.second << endl;
		}
		vcflistunvalid.close();
			
		
		
		v_message = " > Joining VCF files ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);
		string vcfoutlog = v_output_adjusted + "/vcf/log/combined.log";
	//	cmd = v_bcftools + " concat --threads " + v_threads + " -a -f " + vcfvalid + " -o " + vcfout + " >" + vcfoutlog;
		cmd = v_bcftools + " concat -a -f " + vcfvalid + " -o " + vcfout + " >" + vcfoutlog;
		
		string concat = GetStdoutFromCommand(cmd.c_str());
	//	cout << concat << endl;
		if (! fileExists(vcfout.c_str())) {cout << "Something went wrong joining the VCF files!" << endl; return;}
		if (filesize(vcfout.c_str()) == 0) {cout << "Something went wrong joining the VCF files!" << endl; return;}
		v_message = " > Joining VCF files - done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);

	}






// GVCF mode
	if (v_gvcf == 1) {	
	
		v_message = " > Running HaplotypeCaller ...";
		screen_message (screen_size, 0, v_message, 2, v_quiet);
		

		string samplelist = v_output_adjusted + "/split_vcf/bamlist.list";
		ofstream OUT;
		OUT.open (samplelist.c_str());
		for (auto item : filedb)
		{
			OUT << item << endl;
		}
		OUT.close();
		

		if (((v_mhc == 0 && v_chr6 == 0)) && (v_bed == ""))
		{
			map <pair<string,int>,string> regions_per_position;
			for (auto region : regions)
			{
				vector <string> collums;
				boost::split(collums,region,boost::is_any_of(":"));
				string chr = collums[0];
				vector <string> data;
				boost::split(data,collums[1],boost::is_any_of("-"));
				int start = stoi(data[0]);
				pair <string,int> k = make_pair(chr,start);
				regions_per_position[k] = chr + "\t" + to_string(start) + "\t" + data[1];
			}			
			v_bed = v_output_adjusted + "/target.bed";
			ofstream OUT;
			OUT.open (v_bed .c_str());

			for (auto item : regions_per_position)
			{
				OUT << item.second << endl;
			}

			OUT.close();
		}

		string gvcf_region = "chr6";
		if (v_mhc == 1) {gvcf_region = "chr6:29700100-33399900";}
		if (v_bed != "") {gvcf_region = v_bed;}
		



		ThreadPool pool(stoi(v_threads));
		std::vector< std::future<int> > results;
		
		int call_count = 0;
		int nregions = regions.size();
		float done = 0;
		int total = filepaths.size();
		map <string,string> gvcf_files;
		
		int memmory_per_core = v_memory / stoi(v_threads) ;
		if (memmory_per_core < 1) {memmory_per_core = 1;}
		if (memmory_per_core > 8) {memmory_per_core = 8;}

		for (auto item : filepaths)
		{
			call_count++;
			string bam = item.second;
			string sample = item.first;
			results.emplace_back(
				pool.enqueue([memmory_per_core,bam,call_count,gvcf_region,total,sample,v_output_adjusted,&done,&valid_vcf_files,&unvalid_vcf_files,&LOGout,&gvcf_files]
					{
						
						string vcflog = v_output_adjusted + "/gvcf/log/" + sample + ".hc.log";
						string vcfout = v_output_adjusted + "/gvcf/" + sample + ".g.vcf.gz";

						if (v_continue == 1)
						{
							if (fileExists(vcfout))
							{
								mtx_snps.lock();
								done++;
								float progress = (done / float(total))*100;
								int doneint = int(progress);
								v_message = " > Running HaplotypeCaller ... " + to_string(doneint) + "%";
								screen_message (screen_size, 0, v_message, 2, v_quiet);
								valid_vcf_files[call_count] = vcfout;
								gvcf_files[sample] = vcfout;
								mtx_snps.unlock();
								return 1;
							}
						}




						string cmd = "";
						int runcmd = 1;
						cmd = "cpulimit -l 100 java -Xmx" + to_string(memmory_per_core) + "g -XX:ParallelGCThreads=1 -XX:ConcGCThreads=1 -Djava.util.concurrent.ForkJoinPool.common.parallelism=1 -jar " + v_gatk + " HaplotypeCaller --native-pair-hmm-threads 1 -ERC GVCF -R " + v_ref_snps + " -L " + gvcf_region + " -O " + vcfout + " -I " + bam + " > " + vcflog;
						debug_message(cmd);
				
						string out = "";
						if (runcmd == 1) {out = GetStdoutFromCommand(cmd.c_str());}
						
						mtx_snps.lock();
						done++;
						float progress = (done / float(total))*100;
						int doneint = int(progress);
						v_message = " > Running HaplotypeCaller ... " + to_string(doneint) + "%";
						screen_message (screen_size, 0, v_message, 2, v_quiet);
						mtx_snps.unlock();
						
						if (runcmd == 1)
						{
							int failed = 0;
							if (filesize(vcfout.c_str()) == 0) {failed = 3;}
							if (out.find("ERROR") != std::string::npos) {failed = 1;}
							if (out.find("Failed") != std::string::npos) {failed = 1;}
							if (out.find("Too many") != std::string::npos) {failed = 2;}

							if (wordExistsInFile(vcflog, "ERROR", /*caseSensitive=*/false)) {failed = 3;}
							
							if (failed == 1) {
								mtx_snps.lock();
								cout << endl << "GATK HaplotypeCaller failed on " + sample << endl;
								LOGout << "GATK HaplotypeCaller  failed on " + sample << endl;
								unvalid_vcf_files[call_count] = vcfout;
								mtx_snps.unlock();
		//						exit(0);
								return 1;
							}
							if (failed == 2) {
								mtx_snps.lock();
								cout << endl << "GATK HaplotypeCaller failed because of too many files." << endl;
								cout << "You should adjust 'ulimit -n' to a higher value. Quitting..." << endl;
								LOGout << "GATK HaplotypeCaller failed on " + sample << endl;
								unvalid_vcf_files[call_count] = vcfout;
								mtx_snps.unlock();
								exit(0);
								return 1;
							}
							if (failed == 3) {
								mtx_snps.lock();
								cout << endl << "GATK HaplotypeCaller failed on " + sample << endl;
								LOGout << "GATK HaplotypeCaller failed on " + sample << endl;
								unvalid_vcf_files[call_count] = vcfout;
								mtx_snps.unlock();
		//						exit(0);
								return 1;
							}
							mtx_snps.lock();
							valid_vcf_files[call_count] = vcfout;
							gvcf_files[sample] = vcfout;
							mtx_snps.unlock();
							
						}
						return 1;
					})
			);

		}

		for(auto && result: results){result.get();} // waiting for all threads
		v_message = " > Running HaplotypeCaller - done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);


		string sample_map_file = v_output_adjusted + "/vcf/gvcf_sample_list.txt";
		ofstream GVCF;
		GVCF.open (sample_map_file.c_str());

		for (auto item : gvcf_files)
		{
			GVCF << item.first << "\t" << item.second << endl;
		}
		GVCF.close();

		string workspace = v_output_adjusted + "/gvcf_tmp";

		v_message = " > Joining GVCF files and creating the VCF ...";
		screen_message (screen_size, 0, v_message, 0, v_quiet);

		int DBmemory = v_memory / 2;
		cmd = "java -Xmx" + to_string(DBmemory) + "g -jar " + v_gatk + " GenomicsDBImport --batch-size 50 -L chr6 --reader-threads " + v_threads + " --genomicsdb-workspace-path " + workspace+ " --sample-name-map " + sample_map_file;
		string out = GetStdoutFromCommand(cmd.c_str());

		string vcfout = v_output_adjusted + "/vcf/combined.vcf";
		cmd = "java -Xmx" + to_string(DBmemory) + "g -jar " + v_gatk + " GenotypeGVCFs -R " + v_ref_snps + " -V gendb://" + workspace + " -O " + vcfout;
		out = GetStdoutFromCommand(cmd.c_str());

		v_message = " > Joining GVCF files and creating the VCF ... done";
		screen_message (screen_size, 0, v_message, 1, v_quiet);
	}	

	

	
	
	
	v_message = " > Checking combined file ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);

	vector <string> vcf_data;
	int buffer = stoi(v_threads) * 1000;
	vector <string> head;
	string sampleline;
	map <int,string> snp_data;

	
	string vcfcombined = v_output_adjusted + "/vcf/combined.checked.vcf";
	ofstream COMBVCF;
	COMBVCF.open (vcfcombined .c_str());
	
	int headdone = 0;
	ifstream vcffile (vcfout.c_str());
	for( std::string line; getline( vcffile, line ); )
	{
		if (line == "") {continue;}

		if (headdone == 0) {
			if (line.substr(0,2) == "##") 
			{
				COMBVCF << line << endl;
				continue;
			}
			if (line.substr(0,2) == "#C") 
			{
				COMBVCF << "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set identifier\">" << endl;
				COMBVCF << line << endl;
				headdone = 1;
				continue;
			}
		}
		
		vcf_data.push_back(line);
		
		if (vcf_data.size() == buffer) 
		{
				map <int,string> processed_data;
				
				ThreadPool poolsnps(stoi(v_threads));
				std::vector< std::future<int> > results_snps;

				int line_count = 0;
				for (auto item : vcf_data)
				{
					line_count++;
					string linedata = item;
					results_snps.emplace_back(
						poolsnps.enqueue([line_count,linedata,&processed_data,&snp_data]
							{
								vector <string> collums;
								boost::split(collums,linedata,boost::is_any_of("\t"));
								
								if (snp_data.find(stoi(collums[1])) != snp_data.end()) {return 1;}
								
								if (v_vcf != "") {
									if (collums[4].find('*') != std::string::npos) {
										return 1;
									}
								}
								
								collums[8] = "GT:DP:AD:PS";
								if (v_use_gatk == 1) {collums[8] = "GT:AD:DP:PS";}
								collums[7] = ".";

								mtx_snps.lock();
								snp_data[stoi(collums[1])] = collums[0] + "\t" + collums[1] + "\t" + collums[2] + "\t" + collums[3] + "\t" + collums[4] + "\t" + collums[5] + "\t" + collums[6] + "\t" + collums[7] + "\t" + collums[8];
								mtx_snps.unlock();
								
								
								int position = stoi(collums[1]);
								string lineout = collums[0];
								for (int a = 1; a <= 8; a++){lineout.append("\t" + collums[a]);}
								
								for (int a = 9; a < collums.size(); a++)
								{
									if (collums[a] == ".") {
										lineout.append("\t.:.:.:.");
										continue;
									}

								    size_t found = collums[a].find("./.");
								    if (found != std::string::npos) {
										lineout.append("\t.:.:.:.");
										continue;
									}
    

									if (collums[a] != ".") {
										vector <string> fields;
										boost::split(fields,collums[a],boost::is_any_of(":"));
										boost::replace_all(fields[0], "|", "/"); 
										lineout.append("\t" + fields[0] + ":" + fields[1] + ":" + fields[2] + ":.");
									}
								}
								mtx_snps.lock();
								processed_data[position] = lineout;
								mtx_snps.unlock();
								return 1;
							})
					);
					line_count++;
				}
				
				for(auto && result: results_snps){result.get();} // waiting for all threads
				vcf_data.clear();
				
				for (auto pos : processed_data)
				{
					COMBVCF << pos.second << endl;
				}
				processed_data.clear();
		}
	}
	vcffile.close();


	
	map <int,string> processed_data;
	
	ThreadPool poolsnps(stoi(v_threads));
	std::vector< std::future<int> > results_snps;

	int line_count = 0;
	for (auto item : vcf_data)
	{
		line_count++;
		string linedata = item;
		results_snps.emplace_back(
			poolsnps.enqueue([line_count,linedata,&processed_data,&snp_data]
				{
					
					vector <string> collums;
					boost::split(collums,linedata,boost::is_any_of("\t"));
					
					if (snp_data.find(stoi(collums[1])) != snp_data.end()) {return 1;}
					
					if (v_vcf != "") {
						if (collums[4].find('*') != std::string::npos) {
							return 1;
						}
					}

					collums[8] = "GT:DP:AD:PS";
					if (v_use_gatk == 1) {collums[8] = "GT:AD:DP:PS";}
					collums[7] = ".";

					mtx_snps.lock();
					snp_data[stoi(collums[1])] = collums[0] + "\t" + collums[1] + "\t" + collums[2] + "\t" + collums[3] + "\t" + collums[4] + "\t" + collums[5] + "\t" + collums[6] + "\t" + collums[7] + "\t" + collums[8] ;
					mtx_snps.unlock();
					

								
					int position = stoi(collums[1]);
					string lineout = collums[0];
					for (int a = 1; a <= 8; a++){lineout.append("\t" + collums[a]);}
					
					for (int a = 9; a < collums.size(); a++)
					{
						if (collums[a] == ".") {
							lineout.append("\t.:.:.:.");
							continue;
						}
						
						size_t found = collums[a].find("./.");
						if (found != std::string::npos) {
							lineout.append("\t.:.:.:.");
							continue;
						}

						if (collums[a] != ".") {
							vector <string> fields;
							boost::split(fields,collums[a],boost::is_any_of(":"));
							boost::replace_all(fields[0], "|", "/"); 
							lineout.append("\t" + fields[0] + ":" + fields[1] + ":" + fields[2] + ":.");
						}
					}
					mtx_snps.lock();
					processed_data[position] = lineout;
					mtx_snps.unlock();
					return 1;
				})
		);
		line_count++;
	}
	
	for(auto && result: results_snps){result.get();} // waiting for all threads
	vcf_data.clear();
	
	for (auto pos : processed_data)
	{
		COMBVCF << pos.second << endl;
	}
	processed_data.clear();
	vcf_data.clear();
	COMBVCF.close();

	v_message = " > Checking combined file - done";
	screen_message (screen_size, 0, v_message, 1, v_quiet);
	








	v_message = " > Treating VCF ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);
	processed_data.clear();
	vcf_data.clear();
//	snp_data.clear();
	head.clear();
	vector <string> samples;
	
	string vcftreat = v_output_adjusted + "/vcf/combined.checked.treated.vcf";
	string log = v_output_adjusted + "/vcf/combined.checked.treated.log";
	ofstream COMBTREAT;
	COMBTREAT.open (vcftreat.c_str());
	ofstream TREATLOG;
	TREATLOG.open (log.c_str());
	map <int,string> changed_data;

	
	headdone = 0;
	ifstream vcfcheck (vcfcombined.c_str());
	for( std::string line; getline( vcfcheck, line ); )
	{
		if (line == "") {continue;}
		
		if (headdone == 0) {
			if (line.substr(0,2) == "##") 
			{
				COMBTREAT << line << endl;
				continue;
			}
			if (line.substr(0,2) == "#C") 
			{
				boost::split(samples,line,boost::is_any_of("\t"));
				COMBTREAT << line << endl;
				headdone = 1;
				continue;
			}
		}
		
//		vector <string> data;
//		boost::split(data,line,boost::is_any_of("\t"));
		
		vcf_data.push_back(line);
		
		if (vcf_data.size() == buffer) 
		{
		
				map <int,string> processed_data;
				
				ThreadPool poolsnps(stoi(v_threads));
				std::vector< std::future<int> > results_snps;

				int line_count = 0;
				for (auto item : vcf_data)
				{
					line_count++;
					string linedata = item;
					results_snps.emplace_back(
						poolsnps.enqueue([line_count,linedata,&processed_data,&samples,&changed_data]
							{
								vector <string> collums;
								boost::split(collums,linedata,boost::is_any_of("\t"));
								int position = stoi(collums[1]);
								string lineout = collums[0];
								string change = "";
								
								for (int a = 1; a <= 8; a++){lineout.append("\t" + collums[a]);}
								
								float missings = 0;
								
								for (int a = 9; a < collums.size(); a++)
								{
									string newdata = treat_genotype(collums[a],2,"no",1,0);
									if (newdata.substr(0,1) == ".") {missings++;}
									if (newdata.substr(2,1) == ".") {missings++;}
									lineout.append("\t" + newdata);
									if (newdata != collums[a]) 
									{
										string changeline = to_string(position) + "\t" + samples[a] + "\tGT:DP:AD:PS\t" + collums[a] + "\t" + newdata + "\n";
										if (v_use_gatk == 1) {changeline = to_string(position) + "\t" + samples[a] + "\tGT:AD:DP:PS\t" + collums[a] + "\t" + newdata + "\n";}
										change.append(changeline);
									}
								}
								float miss_ratio = missings / float(((collums.size() - 9) * 2));
								mtx_snps.lock();
								if (miss_ratio <= v_delta) {processed_data[position] = lineout;}
								if (change != "") {changed_data[position] = change;}
								if (miss_ratio > v_delta) {changed_data[position].append(to_string(position) + "\tremoved - missing ratio = " + to_string(miss_ratio) + "\n");}
								mtx_snps.unlock();
								return 1;
							})
					);
					line_count++;
				}
				
				for(auto && result: results_snps){result.get();} // waiting for all threads
				vcf_data.clear();
				
				for (auto pos : processed_data)
				{
					COMBTREAT << pos.second << endl;
				}
				processed_data.clear();
				
		}
		
	}
	vcffile.close();

	
	ThreadPool pooltreat(stoi(v_threads));
	std::vector< std::future<int> > results_treat;

	line_count = 0;
	for (auto item : vcf_data)
	{
		line_count++;
		string linedata = item;
		results_treat.emplace_back(
			pooltreat.enqueue([line_count,linedata,&processed_data,&samples,&changed_data]
				{
					vector <string> collums;
					boost::split(collums,linedata,boost::is_any_of("\t"));
					int position = stoi(collums[1]);
					string lineout = collums[0];
					string change = "";
					for (int a = 1; a <= 8; a++){lineout.append("\t" + collums[a]);}
					
						float missings = 0;
						
						for (int a = 9; a < collums.size(); a++)
						{
							string newdata = treat_genotype(collums[a],2,"no",1,0);
							if (newdata.substr(0,1) == ".") {missings++;}
							if (newdata.substr(2,1) == ".") {missings++;}
							lineout.append("\t" + newdata);
							if (newdata != collums[a]) 
							{
								string changeline = to_string(position) + "\t" + samples[a] + "\tGT:DP:AD:PS\t" + collums[a] + "\t" + newdata + "\n";
								if (v_use_gatk == 1) {changeline = to_string(position) + "\t" + samples[a] + "\tGT:AD:DP:PS\t" + collums[a] + "\t" + newdata + "\n";}
								change.append(changeline);
							}
						}
						float miss_ratio = missings / float(((collums.size() - 9) * 2));
						mtx_snps.lock();
						if (miss_ratio <= v_delta) {processed_data[position] = lineout;}
						if (change != "") {changed_data[position] = change;}
						if (miss_ratio > v_delta) {changed_data[position].append(to_string(position) + "\tremoved - missing ratio = " + to_string(miss_ratio) + "\n");}
						mtx_snps.unlock();
						return 1;
				})
		);
		line_count++;
	}
	
	for(auto && result: results_treat){result.get();} // waiting for all threads
	vcf_data.clear();
				
	for (auto pos : processed_data)
	{
		COMBTREAT << pos.second << endl;
	}
	
	for (auto pos : changed_data)
	{
		TREATLOG << pos.second;
	}
			
	processed_data.clear();
	vcf_data.clear();
	vcfcheck.close();
	COMBTREAT.clear();
	TREATLOG.close();
	

	
	int thsub = stoi(v_threads);
	if (thsub > 30) {thsub = 30;}


	debug_message("Trimming VCF - start");
	string outvcftrim = v_output_adjusted + "/vcf/combined.checked.treated.trim.vcf";
//	cmd = v_bcftools + " view --threads " + to_string(thsub) + " --trim-alt-alleles -o " + outvcftrim + " " +  vcftreat;
	cmd = v_bcftools + " view --trim-alt-alleles -o " + outvcftrim + " " +  vcftreat;
	GetStdoutFromCommand(cmd.c_str());

	string outvcfminac = v_output_adjusted + "/vcf/combined.checked.treated.trim.minac.vcf";
//	cmd = v_bcftools + " view --threads " + to_string(thsub) + " --min-ac 1 -o " + outvcfminac + " " +  outvcftrim;
	cmd = v_bcftools + " view --min-ac 1 -o " + outvcfminac + " " +  outvcftrim;
	GetStdoutFromCommand(cmd.c_str());
	debug_message("Trimming VCF - done");


	string outvcfnorm = v_output_adjusted + "/vcf/combined.checked.treated.trim.minac.norm.vcf";
	debug_message("VCF Normalization - start");
	string refhg38 = v_db + "/reference/hg38/hg38_sub.fasta";
//	cmd = v_bcftools + " norm --threads " + to_string(thsub) + " -f " + refhg38 + " -o " + outvcfnorm + " " + outvcfminac;
	cmd = v_bcftools + " norm -f " + refhg38 + " -o " + outvcfnorm + " " + outvcfminac;
	string norm = GetStdoutFromCommand(cmd.c_str());
	debug_message("VCF Normalization - done");

	v_message = " > Treating VCF - done";
	screen_message (screen_size, 0, v_message, 1, v_quiet);



	if (v_phase == 0)
	{
		return;
	}



	v_message = " > Phasing - loading VCF ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);
	debug_message("Phasing with whatshap - loading VCF ...");

	head.clear();
	samples.clear();
	snp_data.clear();
	vcf_data.clear();
	sampleline = "";
	processed_data.clear();
	map <pair<int,string>,string> treated_vcf_data;
	

	headdone = 0;
	ifstream vcfnorm(outvcfnorm.c_str());
	for( std::string line; getline( vcfnorm, line ); )
	{
		if (line == "") {continue;}
		
		if (headdone == 0) {
			if (line.substr(0,2) == "##") 
			{
				head.push_back(line);
				continue;
			}
			if (line.substr(0,2) == "#C") 
			{
				boost::split(samples,line,boost::is_any_of("\t"));
				sampleline = line;
				headdone = 1;
				continue;
			}
		}
		
		vector <string> data;
		boost::split(data,line,boost::is_any_of("\t"));
		
		snp_data[stoi(data[1])] = data[0] + "\t" + data[1] + "\t" + data[2] + "\t" + data[3] + "\t" + data[4] + "\t" + data[5] + "\t" + data[6] + "\t" + data[7] + "\t" + data[8];
		
		for (int a = 9; a < data.size(); a++)
		{
			pair <int,string> k;
			k = make_pair(stoi(data[1]),samples[a]);
			treated_vcf_data[k] = data[a];
		}
	}
	vcfnorm.close();

	debug_message("Phasing - loading VCF - done");
	
	

	
	
	
	debug_message("Whatshap - start");
	

	vector <string> phasing_cmds;
	vector <string> split_cmds;
	vector <string> trim_cmds;
	vector <string> delfiles;
	vector <string> gzfiles;
	
	for (int a = 9; a < samples.size(); a++)
	{
		string sample = samples[a];
		string vcfout = v_output_adjusted + "/phasing/split_vcf/" + sample + ".vcf";
		string vcfouttrim = v_output_adjusted + "/phasing/split_vcf/" + sample + ".trim.vcf";
		string vcfoutwhats = v_output_adjusted + "/phasing/split_vcf/" + sample + ".trim.whats.vcf";
		delfiles.push_back(vcfout);
		delfiles.push_back(vcfouttrim);
		gzfiles.push_back(vcfoutwhats);
		
		string cmd = v_bcftools + " view --threads 1 -s " + sample + " " + outvcfnorm + " -o " + vcfout;
		split_cmds.push_back(cmd);
		cmd = v_bcftools + " view --threads " + to_string(thsub) + " --trim-alt-alleles --min-ac 1 " + vcfout + " -o " + vcfouttrim;
		trim_cmds.push_back(cmd);
		
		string bam = "";
		for (auto item: filedb)
		{
			if (item.find(sample) != std::string::npos) {bam = item;}
		}
		cmd = v_whats + " phase --indels -r " + v_ref_snps + " -o " + vcfoutwhats + " " + vcfouttrim + " " + bam;
//		cout << cmd << endl;
		phasing_cmds.push_back(cmd);
	}
	


	v_message = " > Phasing - splitting VCF ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);


	int run_count = 0;
	int cmdsize = split_cmds.size();
	int done = 0;
	ThreadPool poolsplit(thsub);
	std::vector< std::future<int> > results_split;
	line_count = 0;
	for (auto item : split_cmds)
	{
		line_count++;
		string linedata = item;
		results_split.emplace_back(
			poolsplit.enqueue([line_count,linedata,&done,cmdsize]
				{
					GetStdoutFromCommand(linedata.c_str());
					mtx_snps.lock();
					done++;
					float ratio = (done / float(cmdsize))*100;
					int ratioint = int(ratio);
					v_message = " > Phasing - splitting VCF ... " + to_string(ratioint) + "%";
					screen_message (screen_size, 0, v_message, 2, v_quiet);
					mtx_snps.unlock();
					return 1;
				})
		);
		line_count++;
	}
	
	for(auto && result: results_split){result.get();} // waiting for all threads
	debug_message("Split - end");





	v_message = " > Phasing - trimming VCF ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);
	cmdsize = trim_cmds.size();
	
	done = 0;
	ThreadPool pooltrimsub(thsub);
	std::vector< std::future<int> > results_trimsub;
	line_count = 0;
	for (auto item : trim_cmds)
	{
		line_count++;
		string linedata = item;
		results_trimsub.emplace_back(
			pooltrimsub.enqueue([line_count,linedata,&done,cmdsize]
				{
					GetStdoutFromCommand(linedata.c_str());
					mtx_snps.lock();
					done++;
					float ratio = (done / float(cmdsize))*100;
					int ratioint = int(ratio);
					v_message = " > Phasing - splitting VCF ... " + to_string(ratioint) + "%";
					screen_message (screen_size, 0, v_message, 2, v_quiet);
					mtx_snps.unlock();
					return 1;
				})
		);
		line_count++;
	}
	
	for(auto && result: results_trimsub){result.get();} // waiting for all threads


	v_message = " > Phasing - whatshap ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);

	
	run_count = 0;
	cmdsize = phasing_cmds.size();
	done = 0;

	ThreadPool poolwhats(stoi(v_threads));
	std::vector< std::future<int> > results_whats;

	for (auto item : phasing_cmds)
	{
		run_count++;
		results_whats.emplace_back(
			poolwhats.enqueue([run_count,item,cmdsize,&done]
				{
					GetStdoutFromCommand(item.c_str());
					mtx_snps.lock();
					done++;
					float ratio = (done / float(cmdsize)) * 100;
					int ratioint = int(ratio);
					v_message = " > Phasing - whatshap ... " + to_string(ratioint) + "%";
					screen_message (screen_size, 0, v_message, 2, v_quiet);
					mtx_snps.unlock();
					return 1;
				})
		);
	}
	
	for(auto && result: results_whats){result.get();} // waiting for all threads
//	results_whats.clear();




	v_message = " > Phasing - writing new VCF ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);
	debug_message("Whatshap - reload VCF - start");

	map <pair<int,string>,string> original_allele_code;
	for (auto item : snp_data)
	{
		int pos = item.first;
		string info = item.second;
		vector <string> data;
		boost::split(data,info,boost::is_any_of("\t"));
		vector <string> alleles;
		string subtext = data[3] + "," + data[4];
		boost::split(alleles,subtext,boost::is_any_of(","));
		for (int a = 0; a < alleles.size();a++)
		{
			pair <int,string> k;
			k = make_pair(pos,alleles[a]);
			original_allele_code[k] = to_string(a);
		}
	}
	debug_message("Whatshap - reload VCF - done");



	debug_message("Writing new VCF file after whatshap - start");

	vector <string> subsamples;
	for (int a = 9; a < samples.size(); a++)
	{
		string sample = samples[a];
		
		string vcfoutwhats = v_output_adjusted + "/phasing/split_vcf/" + sample + ".trim.whats.vcf";
		ifstream vcffile (vcfoutwhats.c_str());
		vector <string> subsamples;
		for( std::string line; getline( vcffile, line ); )
		{
			if (line == "") {continue;}
			if (line.substr(0,2) == "##") {continue;}
			if (line.substr(0,2) == "#C") {boost::split(subsamples,line,boost::is_any_of("\t")); continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			int pos = stoi(data[1]);
			
			vector <string> alleles;
			string subtext = data[3] + "," + data[4];
			boost::split(alleles,subtext,boost::is_any_of(","));
			
			for (int a = 9; a < data.size(); a++)
			{
				pair <int,string> v;
				v = make_pair(pos,subsamples[a]);
				string originaldata = treated_vcf_data[v];
				vector <string> original_fields;
				boost::split(original_fields,originaldata,boost::is_any_of(":"));
				
				
				string info = data[a];
				vector <string> fields;
				boost::split(fields,info,boost::is_any_of(":"));
				vector <string> suballeles;
				boost::split(suballeles,fields[0],boost::is_any_of("/"));
				if (suballeles.size() == 1) {boost::split(suballeles,fields[0],boost::is_any_of("|"));}
				string currentA = "";
				if (suballeles[0] != ".") {
					currentA = alleles[stoi(suballeles[0])];
				}
				string currentB = "";
				if (suballeles[1] != ".") {
					currentB = alleles[stoi(suballeles[1])];
				}
				
				string currentC = ".";
				string currentD = ".";
				
				int phased = 0;
				if (info.find("|") != std::string::npos) {phased = 1;}
				
				pair <int,string> j;
				j = make_pair(pos,currentA);
				string oldA = original_allele_code[j];
				if (currentA == ".") {oldA = ".";}
				if (currentA == "") {oldA = ".";}
				
				pair <int,string> h;
				h = make_pair(pos,currentB);
				string oldB = original_allele_code[h];
				if (currentB == ".") {oldB = ".";}
				if (currentB == "") {oldB = ".";}
				
				pair <int,string> i;
				i = make_pair(pos,currentC);
				string oldC = original_allele_code[i];
				if (currentC == ".") {oldC = ".";}
				if (currentC == "") {oldC = ".";}

				pair <int,string> l;
				l = make_pair(pos,currentD);
				string oldD = original_allele_code[l];
				if (currentD == ".") {oldD = ".";}
				if (currentD == "") {oldD = ".";}
				
				
				string newinfo = oldA;
				if (phased == 0) {newinfo.append("/");}
				if (phased == 1) {newinfo.append("|");}
				newinfo.append(oldB);
				
				newinfo.append(":" + original_fields[1]);
				newinfo.append(":" + original_fields[2]);
				newinfo.append(":" + fields[3]);
				
				pair <int,string> k;
				k = make_pair(pos,subsamples[a]);
				treated_vcf_data[k] = newinfo;
			}
		}
		vcffile.close();
	}



	string outvcfphased = v_output_adjusted + "/vcf/combined.checked.treated.trim.minac.norm.phased.vcf";
	ofstream phasedVCF;
	phasedVCF.open (outvcfphased.c_str());
	for (auto item : head)
	{
		phasedVCF << item << endl;
	}
	phasedVCF << sampleline << endl;
	
	for (auto item : snp_data)
	{
		int pos = item.first;
		string info = item.second;
		phasedVCF << info;
		
		for (int a = 9; a < samples.size(); a++)
		{
			string sample = samples[a];
			pair <int,string> k;
			k = make_pair(pos,sample);
			string value = treated_vcf_data[k];
			phasedVCF << "\t" << value;
		}
		phasedVCF << endl;
	}
	phasedVCF.close();
	debug_message("Writing new VCF file after whatshap - end");
	v_message = " > Phasing - done";
	screen_message (screen_size, 0, v_message, 1, v_quiet);
	
	
	
	
	
	
	
	
	
	
	
	v_message = " > Cleaning temporary files ...";
	screen_message (screen_size, 0, v_message, 2, v_quiet);

	for (auto item: delfiles) {
		removefile(item,v_debug);
	}



	ThreadPool poolgz(stoi(v_threads));
	std::vector< std::future<int> > results_gz;
	line_count = 0;
	for (auto item : gzfiles)
	{
		line_count++;
		string linedata = item;
		results_gz.emplace_back(
			poolgz.enqueue([line_count,linedata]
				{
					string cmd = "bgzip -f " + linedata;
					GetStdoutFromCommand(cmd.c_str());
					return 1;
				})
		);
		line_count++;
	}
	
	for(auto && result: results_gz){result.get();} // waiting for all threads
	
	
	
	
	
	v_message = " > Cleaning temporary files - done";
	screen_message (screen_size, 0, v_message, 1, v_quiet);


    v_message = "Computation done.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
	LOGout << v_message << endl;
	LOGout.close();

}



//  hla-mapper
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
#include <filesystem>

#include "map.hpp"
#include "external.hpp"
#include "functions.hpp"
#include "ThreadPool.hpp"


namespace fs = std::filesystem;

mutex mtxp;

int minhit = 3;


void main_preselect ()
{

    if (v_nanopore == 1) {minhit = 20;}
	
	
	int v_check = 0;
    if (v_r0 != "") {v_check = 1;}
    if ((v_r1 != "") && (v_r2 != "")) {v_check = 1;}
    if (v_bam != "") {v_check = 1;}
    if ((v_r1 != "") && (v_r1 == v_r2)) {warnings.push_back("r1 and r2 must be two different files!"); v_check = 0;}
	
	if ((v_r1 != "") && (v_sample == "")) 
	{
		string basefile = v_r1;
		string basename = basefile.substr(basefile.find_last_of("/\\") + 1);
		v_sample = basename; 
		boost::algorithm::replace_all(v_sample, ".fastq.gz", "");
		boost::algorithm::replace_all(v_sample, ".fastq", "");
		boost::algorithm::replace_all(v_sample, ".fq.gz", "");
		boost::algorithm::replace_all(v_sample, ".fq", "");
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
		v_sample = v_sample + "_";
	}


	if ((v_bam != "") && (v_sample == "")) 
	{
		string basefile = v_bam;
		string basename = basefile.substr(basefile.find_last_of("/\\") + 1);
		v_sample = basename;
		boost::algorithm::replace_all(v_sample, ".bam", "");
		boost::algorithm::replace_all(v_sample, ".BAM", "");
		v_sample = v_sample + "_";
	}
	
	if (v_sample == "") {v_check = 0;}
	
	

    if (((v_db == "") || (v_sample == "")) || (v_check == 0))
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Program:   " + Program_name + "::select";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Version:   " + Program_version + ", " + Program_date;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        help_message (screen_size, 0,   "Goal:      Pre-filter HLA-like sequences using motif detection.", 1, v_quiet);
        help_message (screen_size, 0,   "           Uses pattern-based algorithms to identify reads that resemble HLA", 1, v_quiet);
        help_message (screen_size, 0,   "           gene sequences from FASTQ or BAM files. Serves as a rapid", 1, v_quiet);
        help_message (screen_size, 0,   "           preprocessing step to enrich for potential HLA reads before", 1, v_quiet);
        help_message (screen_size, 0,   "           detailed mapping, though selected reads may include non-HLA", 1, v_quiet);
        help_message (screen_size, 0,   "           sequences with similar motifs. Automatically called by the", 1, v_quiet);
        help_message (screen_size, 0,   "           'map' function when processing fastq or BAM data.", 1, v_quiet);
        help_message (screen_size, 0,   "", 1, v_quiet);
        
        v_message = "Usage:     hla-mapper select -r1 R1.gz -r2 R2.gz <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "           hla-mapper select -bam sample.bam <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "           hla-mapper select --help";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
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
        help_message (screen_size, 2,   "                      specified, hla-mapper derives it from input filename.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-output    [STRING]   Output directory [default: input directory]", 1, v_quiet);
        help_message (screen_size, 2,   "                      Directory for output files. ", 1, v_quiet);
        help_message (screen_size, 2,   "                      If not specified, creates 'hla-mapper' subdirectory ", 1, v_quiet);
        help_message (screen_size, 2,   "                      next to input file.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-threads   [INTEGER]  Number of processing threads [default: " + v_threads + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                      hla-mapper auto-detects available CPU cores and,", 1, v_quiet);
        help_message (screen_size, 2,   "                      assigns half (maximum " + to_string(maxthreads) + " threads per run).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        screen_message (screen_size, 2, "--skip_unmapped       Skip unmapped reads (not recommended)", 1, v_quiet);
        help_message (screen_size, 2,   "                      Excludes unmapped reads from BAM processing.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Faster execution but not recommended, as", 1, v_quiet);
        help_message (screen_size, 2,   "                      some valid HLA reads may be among unmapped reads.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--quiet               Suppress verbose output", 1, v_quiet);
        help_message (screen_size, 2,   "                      Disables progress messages and verbose logging.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

       screen_message (screen_size, 2, "--help                Detailed description of each option and flag", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 0, "", 1, v_quiet);
        return;
    }
    

    if (v_callint == 0) {
        
        if (v_bam != "") {
            ifstream file_bam(v_bam.c_str());
            if (!file_bam)
            {
                warnings.push_back ("This BAM file is not accessible.");
                v_sample = "";
                v_r1 = "";
                v_r2 = "";
                v_bam = "";
                main_map();
                return;
            }
            file_bam.close();
        }

        if (v_r1 != "") {
            ifstream file_r1(v_r1.c_str());
            if (!file_r1)
            {
                warnings.push_back ("This FASTQ file is not accessible.");
                v_sample = "";
                v_r1 = "";
                main_map();
                return;
            }
            file_r1.close();
        }

        if (v_r0 != "") {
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
        
        
        if (v_r2 != "") {
            ifstream file_r2(v_r2.c_str());
            if (!file_r2)
            {
                warnings.push_back ("This FASTQ file is not accessible.");
                v_sample = "";
                v_r2 = "";
                main_map();
                return;
            }
            file_r2.close();
        }
        
        
        if (((ends_with(v_r1,".fq")) && (ends_with(v_r2,".gz"))) || ((ends_with(v_r2,".fq")) && (ends_with(v_r1,".gz"))))
        {
            
            warnings.push_back ("hla-mapper cannot deal with .fastq and .gz at the same time.");
            v_sample = "";
            v_r1 = "";
            main_map();
            return;
        }
        
        if (((ends_with(v_r1,".fastq")) && (ends_with(v_r2,".gz"))) || ((ends_with(v_r2,".fastq")) && (ends_with(v_r1,".gz"))))
        {
            
            warnings.push_back ("hla-mapper cannot deal with .fastq and .gz at the same time.");
            v_sample = "";
            v_r1 = "";
            main_map();
            return;
        }
        
        if (((v_r1 != "") && (v_r2 == "")) || ((v_r1 == "") && (v_r2 != "")))
        {
            warnings.push_back ("You must indicate r1 and r2 when using paired-end sequencing data.");
            v_sample = "";
            v_r1 = "";
            main_map();
            return;
        }
        
        // checking database
        string v_db_info = "";
		if (v_rna == 0) {v_db_info = v_db + "/db_dna.info";}
		if (v_rna == 1) {v_db_info  = v_db + "/db_rna.info";}
		
        boost::replace_all(v_db_info, "\\ ", " ");

        if (! fileExists(v_db_info))
        {
            v_message = "Could not access the database " + v_db;
            warnings.push_back (v_message);
            v_sample = "";
            v_r1 = "";
            main_map();
            return;
        }
  
  
        ifstream file_db(v_db_info.c_str());
        int db_version_ok = 0;
        for( std::string line; getline( file_db, line ); )
        {
            if (line == dbengine) {
                db_version_ok = 1;
                continue;
            }
        }
        file_db.close();
        
        
        if (db_version_ok == 0) {
            v_message = "The database is not compatible with this version of hla-mapper.";
            warnings.push_back (v_message);
            v_sample = "";
            v_r1 = "";
            main_map();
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
        
        
        // criando output folder
        if (v_output == "")
        {
            if (v_bam != "") {v_output = findfilepath(v_bam) + "hla-mapper/";}
            if (v_r0 != "") {v_output = findfilepath(v_r0) + "hla-mapper/";}
            if (v_r1 != "") {v_output = findfilepath(v_r1) + "hla-mapper/";}
        }
        
        string v_sample_sub = v_sample.substr(0, v_sample.size()-1);

        v_command = "mkdir " + v_output;
        v_system_out = GetStdoutFromCommand(v_command);
        v_command = "mkdir " + v_output + "/map/";
        v_system_out = GetStdoutFromCommand(v_command);
        v_command = "mkdir " + v_output + "/map/" + v_sample_sub;
        v_system_out = GetStdoutFromCommand(v_command);
        v_command = "mkdir " + v_output + "/map/" + v_sample_sub + "/log";
        v_system_out = GetStdoutFromCommand(v_command);
    
        v_output = v_output + "/map/" + v_sample_sub + "/";
    
        
        string v_general_log = v_output + v_sample_sub + ".log";
        ofstream general_log;
        general_log.open (v_general_log.c_str());
        
    
        screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = Program_name + "::select";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        general_log << v_message << endl;
     
        v_message = "Version " + Program_version;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        general_log << v_message << endl;
       

        v_message = "Number of threads: " + v_threads;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        general_log << v_message << endl;
            
        
        v_message = "Sample: " + v_sample_sub;
        general_log << v_message << endl;
        v_message = "Database: " + v_db;
        general_log << v_message << endl;
        v_message = "Output: " + v_output;
        general_log << v_message << endl;
   }
   
  
    screen_message (screen_size, 0, "Initializing read selection ... please wait ...", 2, v_quiet);

    unordered_map <string,int> motifs_master_pre;
    string motifdbfile = "";
    if(v_rnaseq == 0){motifdbfile = v_db + "/motif/dna/all.txt";}
    if(v_rnaseq == 1){motifdbfile = v_db + "/motif/rna/all.txt";}
    boost::replace_all(motifdbfile, "\\ ", " ");

    if (! fileExists(motifdbfile)) {warnings.push_back("Something is wrong with this hla-mapper database."); return;}

    ifstream motifdb (motifdbfile.c_str());
    for( std::string line; getline( motifdb, line ); )
    {
        if (line == "") {continue;}
        motifs_master_pre[line] = 1;
    }
    motifdb.close();
    
    if ((v_r1 != "") && (v_r2 != "")) {v_map_type = "paired";}
    if (v_r0 != "") {v_map_type = "single";}
    if (v_bam != "") {v_map_type = "unknown";}
 
    
    if (v_bam != "")
    {
        
		map <int,string> depth_results;
		
        fs::path bam(v_bam);
        string filename = bam.filename();

        ensure_bam_is_indexed(v_bam, "Indexing BAM file " + filename);

		string v_command = v_samtools + " coverage -H -q 10 -r chr6:29944500-29944616 " + v_bam;
        string result = GetStdoutFromCommand(v_command.c_str());
		vector <string> data;
		boost::split(data,result,boost::is_any_of("\t"));
		if (data.size() > 5) {depth_results[stoi(data[6])] = "HLA-A";}
		
		
		v_command = v_samtools + " coverage -H -q 10 -r chr6:31355107-31355223 " + v_bam;
        result = GetStdoutFromCommand(v_command.c_str());
		boost::split(data,result,boost::is_any_of("\t"));
		if (data.size() > 5) {depth_results[stoi(data[6])] = "HLA-B";}
		
		v_command = v_samtools + " coverage -H -q 10 -r chr6:31269493-31269525 " + v_bam;
        result = GetStdoutFromCommand(v_command.c_str());
		boost::split(data,result,boost::is_any_of("\t"));
		if (data.size() > 5) {depth_results[stoi(data[6])] = "HLA-C";}
	
		v_command = v_samtools + " coverage -H -q 10 -r chr6:32581557-32581838 " + v_bam;
        result = GetStdoutFromCommand(v_command.c_str());
		boost::split(data,result,boost::is_any_of("\t"));
		if (data.size() > 5) {depth_results[stoi(data[6])] = "HLA-DRB1";}
		
		float reduce = 0;
		string reducegene = "";
		for (auto item : depth_results)
		{
			
			reduce = float(downsampling) / float(item.first);
			reducegene = item.second;
			break;
		}
		
        if ((reduce < 1) && (reducegene != "")) {
			screen_message (screen_size, 0, "Downsampling BAM file to aprox. " + to_string(downsampling) + "X for " + reducegene + " ... ", 2, v_quiet);
			string newbam = v_output + v_sample + "downsampled.bam";
			v_command = v_samtools + " view -h -b -s " + to_string(reduce) + " -o " + newbam + " " + v_bam;
			result = GetStdoutFromCommand(v_command.c_str());
			v_command = v_samtools + " index " + newbam;
			result = GetStdoutFromCommand(v_command.c_str());
			v_bam = newbam;
            screen_message (screen_size, 0, "Downsampling BAM file to aprox. " + to_string(downsampling) + "X for " + reducegene + " ... done", 1, v_quiet);
		}
 
		
		

		
		
        screen_message (screen_size, 0, "Extracting mapped reads from BAM file ... please wait ...", 2, v_quiet);
        
        v_command = v_samtools + " view -H " + v_bam;
        string head = GetStdoutFromCommand(v_command.c_str());
        vector <string> heads;
        boost::split(heads,head,boost::is_any_of("\n"));
        for (auto & item : heads)
        {
            vector <string> data;
            boost::split(data,item,boost::is_any_of("\t"));
            if (data[0] == "@SQ") {if (data[1].substr(3) == "6") {usechr = 0;}}
            if (data[0] == "@SQ") {if (data[1].substr(3) == "chr6") {usechr = 1;}}
        }
        
        v_bed = "";
        if (v_rnaseq == 1) {v_bed = "'" + v_db + "/bed/select_rna.bed'";}
        if (v_rnaseq == 0) {v_bed = "'" + v_db + "/bed/select_dna.bed'";}
		if (v_nanopore == 1) {v_bed = "'" + v_db + "/bed/select_dna_nanopore.bed'";}
        boost::replace_all(v_bed, "\\ ", " ");
 
        screen_message (screen_size, 0, "Extracting mapped reads from BAM file ... please wait ...", 2, v_quiet);
        
        string v_hg38_sam_region = v_output + v_sample + "hg38.region.sam";
        string v_hg38_sam = v_output + v_sample + "hg38.sam";
        string v_read_names = v_output + v_sample + "read_names.txt";
        string v_hg38_bam = v_output + v_sample + "hg38.bam";
        string v_hg38_unmapped = v_output + v_sample + "hg38.unmapped.sam";
        string v_hg38_unmapped_bam = v_output + v_sample + "hg38.unmapped.bam";
        string log = v_output + "/log/hg38_extract_mapped.log";
        string v_r0_tmp = v_output + v_sample + "mapped_r0.tmp.fq";
        string v_r1_tmp = v_output + v_sample + "mapped_r1.tmp.fq";
        string v_r2_tmp = v_output + v_sample + "mapped_r2.tmp.fq";
        

        unordered_map <string,int> reads;

        v_command = "(" + v_samtools + " view -@ " + v_threads + " -ML " + v_bed + " " + v_bam + " | cut -f1) 2> " + log;
        FILE* pipe = popen(v_command.c_str(), "r");
        if (!pipe) {
            warnings.push_back ("Extraction failed!");
            return;
        }
        char buffer[256];
        while (fgets(buffer, sizeof(buffer), pipe) != nullptr) {
            size_t len = std::strcspn(buffer, "\n");
            buffer[len] = '\0';
            reads[buffer]++; 
        }
        int status = pclose(pipe);
        if (reads.size() == 0) {
			warnings.push_back ("Extraction failed!");
            v_callint = 2;
            return;
		}



		if (v_skip_unmapped == 0) {

            screen_message (screen_size, 0, "Extracting unmapped reads from BAM file ... please wait ...", 2, v_quiet);

            string logunmap = v_output + "/log/hg38_extract_unmapped.log";
            v_command = "(" + v_samtools + " view -@ " + v_threads + " -f 4 " + v_bam + " | cut -f1) 2> " + logunmap;
            FILE* pipe = popen(v_command.c_str(), "r");
            if (!pipe) {
                warnings.push_back ("Extraction failed!");
                return;
            }
            char buffer[256];
            while (fgets(buffer, sizeof(buffer), pipe) != nullptr) {
                size_t len = std::strcspn(buffer, "\n");
                buffer[len] = '\0';
                reads[buffer]++; 
            }
            int status = pclose(pipe);
            if (reads.size() == 0) {
                warnings.push_back ("No unmapped reads!");
            } 
        }


        screen_message (screen_size, 0, "Extracting reads using read ids ... please wait ...", 2, v_quiet);
      
		ofstream OUTreads;
        OUTreads.open (v_read_names.c_str());
		for (auto item : reads)
		{
			OUTreads << item.first << endl;
		}
		OUTreads.close();
		
		if (filesize(v_read_names.c_str()) == 0) {
			warnings.push_back ("Extraction failed!");
            return;
		}
        reads.clear();
        
		


        log = v_output + "/log/hg38_extract_readids.log";
		v_command = "(" + v_samtools + " view -h -@ " + v_threads + " -u -N " + v_read_names + " " + v_bam + " | " + v_samtools + " fastq -@ " + v_threads + " -F 0 -0 " + v_r0_tmp + " -1 " + v_r1_tmp + " -2 " + v_r2_tmp + " - ) 2> " + log;
        if (v_nanopore == 1) {        
		    v_command = "(" + v_samtools + " view -h -@ " + v_threads + " -u -N " + v_read_names + " " + v_bam + " | " + v_samtools + " fastq -@ " + v_threads + " -F 0 -T MM,ML,MN -0 " + v_r0_tmp + " -1 " + v_r1_tmp + " -2 " + v_r2_tmp + " - ) 2> " + log;
        }
        system (v_command.c_str());


        v_map_type = "paired";
        double sizemR0 = filesize(v_r0_tmp.c_str());
        double sizemR1 = filesize(v_r1_tmp.c_str());
        double sizemR2 = filesize(v_r2_tmp.c_str());
        if (sizemR0 > sizemR1) {v_map_type = "single";}
        if (sizemR0 <= sizemR1) {v_map_type = "paired";}
        double sizeuR0 = 0;
        double sizeuR1 = 0;
        double sizeuR2 = 0;
        
 
        if ((sizemR0 == 0) && (sizemR1 == 0))
        {
            warnings.push_back ("There is not enough data to be processed. No mapped reads retrieved from BAM.");
            v_sample = "";
            v_r1 = "";
            v_bam = "";
            v_r2 = "";
            v_callint = 2;
            return;
        }

        string file = "";
        if (v_map_type == "paired") {file = v_r1_tmp;}
        if (v_map_type == "single") {file = v_r0_tmp;}

   	
		
		screen_message (screen_size, 0, "Selecting reads ... please wait ...", 2, v_quiet);
        ifstream r1 (file.c_str());
        double bit_processed = 0;
        double counter = 0;
        double filelength = filesize(file.c_str());
        
        ThreadPool pool(stoi(v_threads));
        std::vector< std::future<int> > results;
        
        map <string,string> selected_results;

        for( std::string line; getline( r1, line ); )
        {
            string idr1 = line;
            getline( r1, line );
            string seqr1 = line;
            getline( r1, line );
            string infor1 = line;
            getline( r1, line );
            string qualr1 = line;
            
            std::string s = "/1";
            std::string::size_type i = idr1.find(s);
            if (i != std::string::npos)
                idr1.erase(i, s.length());

                
            results.emplace_back(
            pool.enqueue([idr1, seqr1, infor1, qualr1, &motifs_master_pre, &selected_results,  &bit_processed, &counter, filelength]
            {
                string idr1i = idr1;
                string seqr1i = seqr1;
                string infor1i = infor1;
                string qualr1i = qualr1;


                if (seqr1i.size() < motif_size) {return 1;}
                if (seqr1i.size() < v_size) {return 1;}
 
                int hitcount = 0;
                for (int c = 0; c < (seqr1i.size() - motif_size); c++)
                {
                    string sub = seqr1i.substr(c,motif_size);

                    if ( motifs_master_pre.find(sub) != motifs_master_pre.end() ) {
                        hitcount++;
                        c = c + 1;
						if (v_nanopore == 1) {c = c + 30;}
                    }
                    
                    if (hitcount == minhit) {
                        vector <string> idsub;
                        boost::split(idsub,idr1i,boost::is_any_of(" "));
                        string idgen = idsub[0].substr(1);
                        mtxp.lock();
                        selected_results[idgen] = idr1 + "\n" + seqr1 + "\n" + infor1 + "\n" + qualr1;
                        mtxp.unlock();
                        break;
                    }
                }
                mtxp.lock();
                counter++;
                bit_processed = bit_processed + idr1i.length() + seqr1i.length() + qualr1i.length() + infor1i.length() + 4;
                if (counter == v_buffer)
                {
                   v_message = "Selecting mapped reads ... " + to_string((((bit_processed) / filelength) * 100)) + " %";
                   screen_message (screen_size, 0, v_message, 2, v_quiet);
                   counter = 0;
                }
                mtxp.unlock();
                return 1;
                })
                );
        }
        r1.close();
        for(auto && result: results){result.get();} // waiting for all threads

  
        
        
        if (v_map_type == "paired")
        {
            screen_message (screen_size, 0, "Reading file R2 ... please wait ...", 2, v_quiet);

            map <string,string> results_selected_pair;
            
            ThreadPool pool(stoi(v_threads));
            std::vector< std::future<int> > results;
  
            
            file = v_r2_tmp;
            ifstream r1 (file.c_str());
            for( std::string line; getline( r1, line ); )
            {
                string idr1 = line;
                getline( r1, line );
                string seqr1 = line;
                getline( r1, line );
                string infor1 = line;
                getline( r1, line );
                string qualr1 = line;
                
                std::string s = "/2";
                std::string::size_type i = idr1.find(s);
                if (i != std::string::npos)
                    idr1.erase(i, s.length());

                
                results.emplace_back(
                pool.enqueue([idr1, seqr1, infor1, qualr1, &results_selected_pair, &selected_results]
                {
                    string idr1i = idr1;
                    string seqr1i = seqr1;
                    string infor1i = infor1;
                    string qualr1i = qualr1;
                    
                    vector <string> idsub;
                    boost::split(idsub,idr1i,boost::is_any_of(" "));
                    string idgen = idsub[0].substr(1);

                    if (selected_results.find(idgen) != selected_results.end())
                    {
                        mtxp.lock();
                        results_selected_pair[idgen] = idr1i + "\n" + seqr1i + "\n" + infor1i + "\n" + qualr1i;
                        mtxp.unlock();
                    }
                    return 0;
                })
                );
            }
            for(auto && result: results){result.get();} // waiting for all threads
            r1.close();
            
            

			
            
            screen_message (screen_size, 0, "Writing selected reads ... please wait ...", 2, v_quiet);

            ofstream OUTpairedR1;
            ofstream OUTpairedR2;
            string pairedR1 = v_output + v_sample + "selected.R1.fastq";;
            string pairedR2 = v_output + v_sample + "selected.R2.fastq";
            
  
            OUTpairedR1.open (pairedR1.c_str());
            OUTpairedR2.open (pairedR2.c_str());
            
            for (auto & item : selected_results)
            {
                string id = item.first;
                if (results_selected_pair.find(id) != results_selected_pair.end())
                {
                    OUTpairedR1 << item.second <<  endl;
                    OUTpairedR2 << results_selected_pair[id] << endl;
                }
            }
            
            OUTpairedR1.close();
            OUTpairedR2.close();
  
        }

        
        
        if (v_map_type == "single")
        {
 
            screen_message (screen_size, 0, "Writing selected reads ... please wait ...", 2, v_quiet);

            ofstream OUTpairedR1;
            string pairedR1 = v_output + v_sample + "selected.R0.fastq";
 
            OUTpairedR1.open (pairedR1.c_str());
            
            for (auto & item : selected_results)
            {
                string id = item.first;
                OUTpairedR1 << item.second <<  endl;
            }
            
            OUTpairedR1.close();
        }
  
    }
    
    

    
    

    
    
    if (v_bam == "") {
    
        screen_message (screen_size, 0, "Selecting reads ...  ... please wait ...", 2, v_quiet);
        
        if (v_map_type == "paired"){

            vector <string> selected_results_r1_pre;
            vector <string> selected_results_r2_pre;
        
            if ( (ends_with(v_r1,".fq")) || (ends_with(v_r1,".fastq")) )
            {
                
                ThreadPool pool(stoi(v_threads));
                std::vector< std::future<int> > results;
                
                double filelength = filesize(v_r1.c_str());
  
                ifstream r1 (v_r1.c_str());
                ifstream r2 (v_r2.c_str());
                double bit_processed = 0;
                
                double counter = 0;
 
                for( std::string line; getline( r1, line ); )
                {
                    
                    if (counter == v_buffer) {for(auto && result: results){result.get();} results.clear();} // waiting for all threads}
                    
                    string idr1 = line;
                    getline( r1, line );
                    string seqr1 = line;
                    getline( r1, line );
                    string infor1 = line;
                    getline( r1, line );
                    string qualr1 = line;
                    
                    boost::replace_all(idr1, "/1", "");
                    boost::replace_all(idr1, "/2", "");

 
                    
                    getline( r2, line );
                    string idr2 = line;
                    getline( r2, line );
                    string seqr2 = line;
                    getline( r2, line );
                    string infor2 = line;
                    getline( r2, line );
                    string qualr2 = line;
                    
                    boost::replace_all(idr2, "/1", "");
                    boost::replace_all(idr2, "/2", "");

                    
                    results.emplace_back(
                    pool.enqueue([idr1, seqr1, infor1, qualr1, idr2, seqr2, infor2, qualr2, &motifs_master_pre, &selected_results_r1_pre, &selected_results_r2_pre, &bit_processed,&counter,filelength]
                    {
                        string idr1i = idr1;
                        string seqr1i = seqr1;
                        string infor1i = infor1;
                        string qualr1i = qualr1;
                        string idr2i = idr2;
                        string seqr2i = seqr2;
                        string infor2i = infor2;
                        string qualr2i = qualr2;

  
                        if (seqr1i.size() < motif_size) {return 1;}
                        if (seqr2i.size() < motif_size) {return 1;}
                        if (seqr1i.size() < v_size) {return 1;}
                        if (seqr2i.size() < v_size) {return 1;}

                        int hitcount = 0;
                        for (int c = 0; c < (seqr1i.size() - motif_size); c++)
                        {
                            string sub = seqr1i.substr(c,motif_size);
        
                            if ( motifs_master_pre.find(sub) != motifs_master_pre.end() ) {hitcount++;c++;}
                            if (hitcount == minhit)
                            {
                                vector <string> idsub;
                                boost::split(idsub,idr1i,boost::is_any_of(" "));
                                string idgen = idsub[0].substr(1);
                                
                                mtxp.lock();
                                selected_results_r1_pre.push_back(idr1i + "\n" + seqr1i + "\n+\n" + qualr1i);
                                selected_results_r2_pre.push_back(idr2i + "\n" + seqr2i + "\n+\n" + qualr2i);
                                mtxp.unlock();
                                break;
                            }
                            c++;
                        }
                        mtxp.lock();
                        counter++;
                        bit_processed = bit_processed + idr1i.length() + seqr1i.length() + qualr1i.length() + infor1i.length() + 4;
                        if (counter == v_buffer)
                        {
                           v_message = "Selecting reads ... " + to_string((((bit_processed) / filelength) * 100)) + " %";
                           screen_message (screen_size, 0, v_message, 2, v_quiet);
                           counter = 0;
                        }
                        mtxp.unlock();
                        return 1;
                        })
                        );
                }
                r1.close();
                r2.close();
                for(auto && result: results){result.get();} // waiting for all threads
            }

            
            if ( ends_with(v_r1,".gz"))
                {
                    std::ifstream r1(v_r1, std::ios_base::in | std::ios_base::binary);
                    std::ifstream r2(v_r2, std::ios_base::in | std::ios_base::binary);

                    ThreadPool pool(stoi(v_threads));
                    std::vector< std::future<int> > results;
     
                    try {
                    boost::iostreams::filtering_istream in1;
                    boost::iostreams::filtering_istream in2;
                    in1.push(boost::iostreams::gzip_decompressor());
                    in1.push(r1);
                    in2.push(boost::iostreams::gzip_decompressor());
                    in2.push(r2);
                        
                    int counter = 0;
                    int master_counter = 0;
                    for(std::string str; std::getline(in1, str); )
                    {
                        string idr1 = str;
                        getline( in1, str );
                        string seqr1 = str;
                        getline( in1, str );
                        string infor1 = str;
                        getline( in1, str );
                        string qualr1 = str;
                        
                        getline( in2, str );
                        string idr2 = str;
                        getline( in2, str );
                        string seqr2 = str;
                        getline( in2, str );
                        string infor2 = str;
                        getline( in2, str );
                        string qualr2 = str;
                        
                        
                        boost::replace_all(idr1, "/1", "");
                        boost::replace_all(idr1, "/2", "");
                        boost::replace_all(idr2, "/1", "");
                        boost::replace_all(idr2, "/2", "");
                        
                        results.emplace_back(
                        pool.enqueue([idr1, seqr1, infor1, qualr1, idr2, seqr2, infor2, qualr2, &motifs_master_pre, &selected_results_r1_pre, &selected_results_r2_pre, &counter, &master_counter]
                        {
                            string idr1i = idr1;
                            string seqr1i = seqr1;
                            string infor1i = infor1;
                            string qualr1i = qualr1;
                            string idr2i = idr2;
                            string seqr2i = seqr2;
                            string infor2i = infor2;
                            string qualr2i = qualr2;

                            if (seqr1i.size() < motif_size) {return 1;}
                            if (seqr2i.size() < motif_size) {return 1;}
                            if (seqr1i.size() < v_size) {return 1;}
                            if (seqr2i.size() < v_size) {return 1;}

                            int hitcount = 0;
                            for (int c = 0; c < (seqr1i.size() - motif_size); c++)
                            {
                                string sub = seqr1i.substr(c,motif_size);
            
                                if ( motifs_master_pre.find(sub) != motifs_master_pre.end() ) {hitcount++;c++;}
                                    
                                if (hitcount == minhit) {
                                    vector <string> idsub;
                                    boost::split(idsub,idr1i,boost::is_any_of(" "));
                                    string idgen = idsub[0].substr(1);

                                     mtxp.lock();
                                     selected_results_r1_pre.push_back(idr1i + "\n" + seqr1i + "\n+\n" + qualr1i);
                                     selected_results_r2_pre.push_back(idr2i + "\n" + seqr2i + "\n+\n" + qualr2i);
                                     mtxp.unlock();
                                     break;
                                }
                                c++;
                            }
                            
                            mtxp.lock();
                            counter++;
                            master_counter++;
                            if (counter == v_buffer)
                            {
                               v_message = "Selecting reads ... " + to_string(master_counter) + " processed ...";
                               screen_message (screen_size, 0, v_message, 2, v_quiet);
                               counter = 0;
                            }
                            mtxp.unlock();
                            
                            return 1;
                            })
                            );
                    }
                    r1.close();
                    r2.close();
                    for(auto && result: results){result.get();} // waiting for all threads
                }
                catch(const boost::iostreams::gzip_error& e) {
                    std::cout << e.what() << '\n';
                }
                    
            }
            
            
            
            
            ofstream OUTselectR1;
            ofstream OUTselectR2;
            string selectR1 = v_output + v_sample + "selected.R1.fastq";
            string selectR2 = v_output + v_sample + "selected.R2.fastq";
            OUTselectR1.open (selectR1.c_str());
            OUTselectR2.open (selectR2.c_str());
 
            for (int a = 0; a < selected_results_r1_pre.size(); a++)
            {
                OUTselectR1 << selected_results_r1_pre[a] << endl;
                OUTselectR2 << selected_results_r2_pre[a] << endl;
            }
            
            OUTselectR1.close();
            OUTselectR2.close();
            selected_results_r1_pre.clear();
            selected_results_r2_pre.clear();

        }
 
        
        
        
        
        if (v_map_type == "single"){
            
            vector <string> selected_results_r1_pre;
            vector <string> selected_results_r2_pre;
            
            ThreadPool pool(stoi(v_threads));
            std::vector< std::future<int> > results;
            
            if ((ends_with(v_r0,".fq")) || (ends_with(v_r0,".fastq")))
            {
                ifstream r1 (v_r0.c_str());
                double bit_processed = 0;
                double filelength = filesize(v_r0.c_str());
                double counter = 0;

                for( std::string line; getline( r1, line ); )
                {
                    string idr1 = line;
                    getline( r1, line );
                    string seqr1 = line;
                    getline( r1, line );
                    string infor1 = line;
                    getline( r1, line );
                    string qualr1 = line;
                    
                    results.emplace_back(
                    pool.enqueue([idr1, seqr1, infor1, qualr1,  &motifs_master_pre, &selected_results_r1_pre, &selected_results_r2_pre, &bit_processed,&counter,filelength]
                    {
                        string idr1i = idr1;
                        string seqr1i = seqr1;
                        string infor1i = infor1;
                        string qualr1i = qualr1;

                        if (seqr1i.size() < motif_size) {return 1;}
                        if (seqr1i.size() < v_size) {return 1;}

                        int hitcount = 0;
                        for (int c = 0; c < (seqr1i.size() - motif_size); c++) {
                        
                            string sub = seqr1i.substr(c,motif_size);
        
                            if ( motifs_master_pre.find(sub) != motifs_master_pre.end() ) {hitcount++;c++;}
                            if (hitcount == minhit) {
                                vector <string> idsub;
                                boost::split(idsub,idr1i,boost::is_any_of(" "));
                                string idgen = idsub[0].substr(1);
                                mtxp.lock();
                                selected_results_r1_pre.push_back(idr1i + "\n" + seqr1i + "\n+\n" + qualr1i);
                                mtxp.unlock();
                                break;
                            }
                            c++;
                        }
                        mtxp.lock();
                        counter++;
                        bit_processed = bit_processed + idr1i.length() + seqr1i.length() + qualr1i.length() + infor1i.length() + 4;

                        if (counter == v_buffer)
                        {
                           v_message = "Selecting reads ... " + to_string((((bit_processed) / filelength) * 100)) + " %";
                           screen_message (screen_size, 0, v_message, 2, v_quiet);
                           counter = 0;
                        }
                        mtxp.unlock();
                        return 1;
                        })
                        );
                }
                r1.close();
                for(auto && result: results){result.get();} // waiting for all threads
            }

            
            if ( ends_with(v_r0,".gz"))
                {
                    std::ifstream r1(v_r0, std::ios_base::in | std::ios_base::binary);

                    try {
                    boost::iostreams::filtering_istream in1;
                    in1.push(boost::iostreams::gzip_decompressor());
                    in1.push(r1);
                        
                    int counter = 0;
                    int master_counter = 0;
                    for(std::string str; std::getline(in1, str); )
                    {
                        string idr1 = str;
                        getline( in1, str );
                        string seqr1 = str;
                        getline( in1, str );
                        string infor1 = str;
                        getline( in1, str );
                        string qualr1 = str;
                        
                        results.emplace_back(
                        pool.enqueue([idr1, seqr1, infor1, qualr1, &motifs_master_pre, &selected_results_r1_pre, &selected_results_r2_pre, &counter,&master_counter]
                        {
                            string idr1i = idr1;
                            string seqr1i = seqr1;
                            string infor1i = infor1;
                            string qualr1i = qualr1;

                            if (seqr1i.size() < motif_size) {return 1;}
                            if (seqr1i.size() < v_size) {return 1;}
 
                            int hitcount = 0;
                            for (int c = 0; c < (seqr1i.size() - motif_size); c++)
                            {
                                string sub = seqr1i.substr(c,motif_size);
            
                                if ( motifs_master_pre.find(sub) != motifs_master_pre.end() ) {hitcount++;c++;}
                                if (hitcount == minhit) {
                                    vector <string> idsub;
                                    boost::split(idsub,idr1i,boost::is_any_of(" "));
                                    string idgen = idsub[0].substr(1);
                                    mtxp.lock();
                                    selected_results_r1_pre.push_back(idr1i + "\n" + seqr1i + "\n+\n" + qualr1i);
                                    mtxp.unlock();
                                break;
                                }
                                c++;
                            }
                            
                            mtxp.lock();
                            counter++;
                            master_counter++;
                            if (counter == v_buffer)
                            {
                               v_message = "Selecting reads ... " + to_string(master_counter) + " processed ...";
                               screen_message (screen_size, 0, v_message, 2, v_quiet);
                               counter = 0;
                            }
                            mtxp.unlock();
                            
                            return 1;
                            })
                            );
                    }
                    r1.close();
                    for(auto && result: results){result.get();} // waiting for all threads
                }
                catch(const boost::iostreams::gzip_error& e) {
                    std::cout << e.what() << '\n';
                }
            }
            ofstream OUTselectR1;
            ofstream OUTselectcleanR1;
            string selectR1 = v_output + v_sample + "selected.R0.fastq";
            OUTselectR1.open (selectR1.c_str());
            
            for (int a = 0; a < selected_results_r1_pre.size(); a++)
            {
                OUTselectR1 << selected_results_r1_pre[a] << endl;
            }
            OUTselectR1.close();
            selected_results_r1_pre.clear();
        }
         screen_message (screen_size, 0, "Selecting reads: done", 1, v_quiet);
    }
    
      
    
    screen_message (screen_size, 0, "Trimming selected reads ... please wait ...", 2, v_quiet);

    if (v_map_type == "paired")
    {
        string selectR1 = v_output + v_sample + "selected.R1.fastq";
        string selectR2 = v_output + v_sample + "selected.R2.fastq";
        map <string,string> clean_data_r1;
        map <string,string> clean_data_r2;
        
        thread t1 ([selectR1, &clean_data_r1]{
            ifstream input( selectR1.c_str() );
            for( std::string line; getline( input, line ); )
            {
                string idr1 = line;
                getline( input, line );
                string seqr1 = line;
                getline( input, line );
                string infor1 = line;
                getline( input, line );
                string qualr1 = line;
                
                
                string v_limits = mtrim(seqr1, qualr1);
                vector <string> idsub;
                boost::split(idsub,idr1,boost::is_any_of(" "));
                string idgen = idsub[0].substr(1);
                boost::replace_all(idgen, "/1", "");
                boost::replace_all(idgen, "/2", "");
                if (v_limits != "") {
                    mtxp.lock();
                    clean_data_r1[idgen] = idr1 + "\n" + v_limits;
                    mtxp.unlock();
                }
            }
            input.close();
         });

        
        thread t2 ([selectR2, &clean_data_r2]{
            ifstream input( selectR2.c_str() );
            for( std::string line; getline( input, line ); )
            {
                string idr1 = line;
                getline( input, line );
                string seqr1 = line;
                getline( input, line );
                string infor1 = line;
                getline( input, line );
                string qualr1 = line;
                
                
                string v_limits = mtrim(seqr1, qualr1);
                vector <string> idsub;
                boost::split(idsub,idr1,boost::is_any_of(" "));
                string idgen = idsub[0].substr(1);
                boost::replace_all(idgen, "/1", "");
                boost::replace_all(idgen, "/2", "");

                if (v_limits != "") {
                    mtxp.lock();
                    clean_data_r2[idgen] = idr1 + "\n" + v_limits;
                    mtxp.unlock();
                }
            }
            input.close();
         });
 
        t1.join();
        t2.join();
    
        string selectcleanR1 = v_output + v_sample + "selected.trim.R1.fastq";
        string selectcleanR2 = v_output + v_sample + "selected.trim.R2.fastq";

        ofstream OUTR1;
        ofstream OUTR2;
 
        OUTR1.open (selectcleanR1.c_str());
        OUTR2.open (selectcleanR2.c_str());

        for (auto & item : clean_data_r1)
        {
            if ((clean_data_r2[item.first] != "") && (clean_data_r1[item.first] != ""))
            {
                OUTR1 << item.second << endl;
                OUTR2 << clean_data_r2[item.first] << endl;
                vector <string> seqs;
                boost::split(seqs,item.second,boost::is_any_of("\n"));
                sequence_size_r1[item.first] = seqs[1].size();
                
                
                seqs.clear();
                boost::split(seqs,clean_data_r2[item.first],boost::is_any_of("\n"));
                sequence_size_r2[item.first] = seqs[1].size();
            }
        }
        OUTR1.close();
        OUTR2.close();
        
    }

    
    
    if (v_map_type == "single")
    {
        string selectR1 = v_output + v_sample + "selected.R0.fastq";
        map <string,string> clean_data_r1;
        
            ifstream input( selectR1.c_str() );
            for( std::string line; getline( input, line ); )
            {
                string idr1 = line;
                getline( input, line );
                string seqr1 = line;
                getline( input, line );
                string infor1 = line;
                getline( input, line );
                string qualr1 = line;
                
                
                string v_limits = mtrim(seqr1, qualr1);
                vector <string> idsub;
                boost::split(idsub,idr1,boost::is_any_of(" "));
                string idgen = idsub[0].substr(1);
                boost::replace_all(idgen, "/1", "");
                boost::replace_all(idgen, "/2", "");
                if (v_limits != "") {
                    mtxp.lock();
                    clean_data_r1[idgen] = idr1 + "\n" + v_limits;
                    mtxp.unlock();
                }
            }
            input.close();
 
        
        string selectcleanR1 = v_output + v_sample + "selected.trim.R0.fastq";
 
        ofstream OUTR1;
 
        OUTR1.open (selectcleanR1.c_str());
 
        for (auto & item : clean_data_r1)
        {
            if ((clean_data_r1[item.first] != ""))
            {
                OUTR1 << item.second << endl;
                
                vector <string> seqs;
                boost::split(seqs,item.second,boost::is_any_of("\n"));
                sequence_size_r1[item.first] = seqs[0].size();
            }
        }
        OUTR1.close();
    }
    
    
    if (v_callint == 0) {


        string v_hg38_sam_region = v_output + v_sample + "hg38.region.sam";
        string v_hg38_sam = v_output + v_sample + "hg38.sam";
        string v_read_names = v_output + v_sample + "read_names.txt";
        string v_hg38_bam = v_output + v_sample + "hg38.bam";
        string v_hg38_unmapped = v_output + v_sample + "hg38.unmapped.sam";
        string v_hg38_unmapped_bam = v_output + v_sample + "hg38.unmapped.bam";
        string v_r0_tmp = v_output + v_sample + "mapped_r0.tmp.fq";;
        string v_r1_tmp = v_output + v_sample + "mapped_r1.tmp.fq";;
        string v_r2_tmp = v_output + v_sample + "mapped_r2.tmp.fq";;
        removefile(v_hg38_sam_region,v_debug);
        removefile(v_hg38_bam,v_debug);
        removefile(v_hg38_sam,v_debug);
        removefile(v_hg38_unmapped,v_debug);
        removefile(v_hg38_unmapped_bam,v_debug);

        removefile(v_r0_tmp,v_debug);
        removefile(v_r1_tmp,v_debug);
        removefile(v_r2_tmp,v_debug);

        vector <string> commands;
        string selectcleanR0 = v_output + v_sample + "selected.trim.R0.fastq";
        string selectcleanR1 = v_output + v_sample + "selected.trim.R1.fastq";
        string selectcleanR2 = v_output + v_sample + "selected.trim.R2.fastq";
        string selectR0 = v_output + v_sample + "selected.R0.fastq";
        string selectR1 = v_output + v_sample + "selected.R1.fastq";
        string selectR2 = v_output + v_sample + "selected.R2.fastq";

        commands.push_back(selectcleanR0);
        commands.push_back(selectcleanR1);
        commands.push_back(selectcleanR2);
        commands.push_back(selectR0);
        commands.push_back(selectR1);
        commands.push_back(selectR2);
        commands.push_back(v_read_names);

        ThreadPool pool(2);
        std::vector< std::future<int> > results;
            
        for( auto & item : commands)
            {
 
                results.emplace_back(
                        pool.enqueue([item]
                        {
                            if (! fileExists(item)) {return 1;}
                            string cmd = "gzip " + item;
                            GetStdoutFromCommand(cmd.c_str());
                            return 1;
                        })
                        );
            }
            for(auto && result: results){result.get();} // waiting for all threads


    }

}
    
      

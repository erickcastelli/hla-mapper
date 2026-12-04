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

#include <numeric>
#include <algorithm>
#include <assert.h>

#include "external.hpp"
#include "functions.hpp"
#include "ThreadPool.hpp"
#include "ncopy.hpp"

namespace fs = filesystem;
using namespace std;

mutex mtx_ncopy;

void main_ncopy ()
{

   
    int v_check = 0;
    if (v_output != "") {v_check = 1;}
 
    if (((v_db == "") || (v_check == 0)))
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Program:   " + Program_name + "::ncopy";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Version:   " + Program_version + ", " + Program_date;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        help_message (screen_size, 0,   "Goal:      Determine HLA gene copy numbers and perform copy-aware genotyping.", 1, v_quiet);
        help_message (screen_size, 0,   "           Uses relative read depth analysis against reference genes to", 1, v_quiet);
        help_message (screen_size, 0,   "           detect copy number variations (deletions/duplications) and", 1, v_quiet);
        help_message (screen_size, 0,   "           integrates this information for accurate allele assignment,", 1, v_quiet);
        help_message (screen_size, 0,   "           particularly critical for variable genes like HLA-H and HLA-DRB5.", 1, v_quiet);
        help_message (screen_size, 0,   "", 1, v_quiet);
        
        v_message = "Usage:     hla-mapper ncopy -output map_output_folder <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Usage:     hla-mapper ncopy --help";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "Required input:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-output    [STRING]   The same output folder used with function 'map'", 1, v_quiet);
        help_message (screen_size, 2,   "                      Directory containing mapped data from previous", 1, v_quiet);
        help_message (screen_size, 2,   "                      hla-mapper map run. The function will automatically", 1, v_quiet);
        help_message (screen_size, 2,   "                      locate the /map subdirectory within this path and", 1, v_quiet);
        help_message (screen_size, 2,   "                      process all BAM files found within this directory.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "", 1, v_quiet);
        screen_message (screen_size, 0, "General options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-threads   [INTEGER]  Processing threads [default: " + v_threads + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                      hla-mapper auto-detects available CPU cores and", 1, v_quiet);
        help_message (screen_size, 2,   "                      assigns half (maximum " + to_string(maxthreads) + " threads per run).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-reference [STRING]   Reference gene for copy number [default: TNF]", 1, v_quiet);
        help_message (screen_size, 2,   "                      Stable reference gene assumed to be present in exactly", 1, v_quiet);
        help_message (screen_size, 2,   "                      two copies in all individuals. Read depth ratios", 1, v_quiet);
        help_message (screen_size, 2,   "                      against this gene determine copy numbers for other", 1, v_quiet);
        help_message (screen_size, 2,   "                      HLA genes. Options: HLA-A, HLA-B, HLA-C, HLA-G,", 1, v_quiet);
        help_message (screen_size, 2,   "                      HLA-E, or TNF. TNF recommended for most analyses.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-samples   [STRING]   Sample list file [default: all samples]", 1, v_quiet);
        help_message (screen_size, 2,   "                      Plain text file containing sample names (one per line)", 1, v_quiet);
        help_message (screen_size, 2,   "                      to include in analysis. If not specified, processes", 1, v_quiet);
        help_message (screen_size, 2,   "                      all samples found in the output directory.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-custom    [STRING]   Use customized data from a different dataset", 1, v_quiet);
        help_message (screen_size, 2,   "                      Full path to /customize folder from previous", 1, v_quiet);
        help_message (screen_size, 2,   "                      hla-mapper customize run on compatible dataset.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Use only when datasets share", 1, v_quiet);
        help_message (screen_size, 2,   "                      identical characteristics: same capture kit (WES),", 1, v_quiet);
        help_message (screen_size, 2,   "                      amplicon design, sequencing platform, and chemistry.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Automatically enables --customized flag.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--customized          Use BED from the customize function", 1, v_quiet);
        help_message (screen_size, 2,   "                      Apply customized reference regions generated by", 1, v_quiet);
        help_message (screen_size, 2,   "                      hla-mapper customize. Improves accuracy for WES", 1, v_quiet);
        help_message (screen_size, 2,   "                      and amplicon data by focusing on reliably", 1, v_quiet);
        help_message (screen_size, 2,   "                      sequenced positions.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--help                Detailed description of each option and flag", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--quiet               Suppress verbose output", 1, v_quiet);
         help_message (screen_size, 2,   "                      Disables progress messages and verbose logging.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
       
        screen_message (screen_size, 2, "", 1, v_quiet);
        screen_message (screen_size, 0, "Sequencing platform (choose ONE if not Illumina WGS):", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);
        screen_message (screen_size, 2, "--exome               Whole-exome Sequencing (WES) data ", 1, v_quiet);
        help_message (screen_size, 2,   "                      For Illumina whole-exome capture sequencing data.", 1, v_quiet);
        help_message (screen_size, 2,   "                      Apply WES-specific parameters for copy number analysis.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--nanopore            Oxford Nanopore data", 1, v_quiet);
        help_message (screen_size, 2,   "                      For Oxford Nanopore (ONT) R10.4.1+ long-read data.", 1, v_quiet);
        help_message (screen_size, 2,   "                      R9.4.1 and earlier chemistry versions not supported.", 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        return;
    }

    float mincov = 15; 
	float mindepthratio = 0.45f;
	float mincovref = 5;

  
    // checking database
    debug_message("Checking database - start");
    string v_db_info = v_db + "/db_dna.info";
    boost::replace_all(v_db_info, "\\ ", " ");

    if (! fileExists(v_db_info))
    {
        v_message = "This database is not compatible with hla-mapper.";
        cout << v_message << endl;
        warnings.push_back (v_message);
		v_output = "";
        main_ncopy();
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
        v_message = "There is something wrong with this hla-mapper database.";
        warnings.push_back (v_message);
        v_output = "";
        main_ncopy();
        return;
    }
       
    if (v_output == "") {
        v_message = "You must indicate a valid output folder (same as map)";
        warnings.push_back (v_message);
		v_output = "";
        main_ncopy();
        return;
    }
	
    if ((! fileExists(v_output)) || (! fileExists(v_output + "/map")))
    {
        v_message = "You must indicate a valid output folder (same as map)";
        warnings.push_back (v_message);
        v_output = "";
        main_ncopy();
        return;
    }
	

    if (v_custom_path != "")
	{

		if (! fileExists(v_custom_path)) {
			v_message = "Invalid /customize folder.";
			warnings.push_back (v_message);
			v_db = "";
			main_ncopy();
			return;
		}

		int valid = 0;
		for (const auto & entry : fs::directory_iterator(v_custom_path))
		{
			string extension = entry.path().extension().string();
			if (extension == ".bed") {valid++;}
		}

		if (valid == 0)
		{
			v_message = "Invalid /customize folder.";
			warnings.push_back (v_message);
			v_db = "";
			main_ncopy();
			return;
		}

		if (fileExists(v_output + "/customize"))
		{
			v_message = "The output folder contains /customize.";
			warnings.push_back (v_message);
			v_db = "";
			main_ncopy();
			return;
		}

		v_command = "cp -r -f " + v_custom_path + " " + v_output + "/customize/";
		string out = GetStdoutFromCommand(v_command); 

		if (! fileExists(v_output + "/customize"))
		{
			v_message = "Something wen't wrong.";
			warnings.push_back (v_message);
			v_db = "";
			main_ncopy();
			return;
		}

		v_customize = 1;

	}


 
    debug_message("Checking database - end");


    debug_message("Checking thresholds - start");

    string thresholds = v_db + "/ncopy/thresholds_wgs.txt";
	if (v_exome == 1) {thresholds = v_db + "/ncopy/thresholds_exome.txt";}
    if (! fileExists(thresholds)) {
        v_message = "There is something wrong with this database!";
        warnings.push_back (v_message);
        main_ncopy();
        return;
    }
    debug_message("Checking thresholds - end");
   
   
   
    
    debug_message("Creating output structure - start");

    v_command = "mkdir " + v_output;
    v_system_out = GetStdoutFromCommand(v_command);
    v_command = "mkdir " + v_output + "/ncopy/";
    v_system_out = GetStdoutFromCommand(v_command);
    v_command = "mkdir " + v_output + "/ncopy/plots/";
    v_system_out = GetStdoutFromCommand(v_command);
  

    if (! fileExists(v_output))
    {
        v_message = "Error creating the output folder.";
        warnings.push_back (v_message);
        v_output = "";
        main_ncopy();
        return;
    }
    debug_message("Creating output structure - end");

        
    debug_message("Copying thresholds when it doesn't exist - start");
    string test_thresholds = v_output + "/ncopy/thresholds.txt";
    if (fileExists(test_thresholds)) {thresholds = test_thresholds;}
    if (! fileExists(test_thresholds))
    {
        v_command = "cp " + thresholds + " " + test_thresholds;
        v_system_out = GetStdoutFromCommand(v_command);
        thresholds = test_thresholds;
    }
   debug_message("Copying thresholds when it doesn't exist - end");
 
    
   map <string,int> samples_to_include;
    if (v_sample_list != "")
    {
         debug_message("loading sample file - start");
         ifstream samplefile(v_sample_list.c_str());
         for( std::string line; getline( samplefile, line ); )
         {
            samples_to_include[line] = 1;
         }
         samplefile.close();
         debug_message("loading sample file - end");
    }




    
        

 
    
    
    
    
    
    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "Program:   " + Program_name + "::ncopy";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Version:   " + Program_version + ", " + Program_date;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Threads:   " + v_threads;
    screen_message (screen_size, 0, v_message, 1, v_quiet);


	if (v_customize == 0)
	{
		if (fileExists(v_output + "/customize"))
		{

			cout << "Attention: Customized data from 'hla-mapper customize' is available." << endl;
			cout << "           Using --customized may improve genotyping accuracy for your" << endl;
			cout << "           specific sequencing platform and dataset characteristics." << endl;
			cout << "           Proceeding with standard configuration." << endl;
		}
	}

    debug_message("Loading bams - start");

    v_message = " > Loading BAM files...";
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    map <string,string> filedb;
    string path_map = v_output + "/map/";
    for (const auto & entry : fs::directory_iterator(path_map))
    {
        string dir_path = entry.path();
        string sample = base_name(dir_path);
		

        if (v_sample_list != ""){
            if (samples_to_include.find(sample) == samples_to_include.end()) {continue;}
        }

        string bamadj = "";
        string bamadjnodup = "";

		bamadj = dir_path + "/" + sample + ".adjusted.bam";
		bamadjnodup = dir_path + "/" + sample + ".adjusted.nodup.bam";

		string modeco = "whole-genome or amplicon data";
		if (v_nanopore == 1) {modeco = "Nanopore data";}
		if (v_exome == 1) {modeco = "Exome data";}
		string coline = "@CO\tProduced by " + Program_name + ", version " + Program_version + ", " + modeco;
 

        if (fileExists(bamadjnodup))
        {
            string cmd = v_samtools + " view -H " + bamadjnodup;
            string head = GetStdoutFromCommand(cmd.c_str());
            int validbam = 0;
            if ((head.find("hla-mapper") != std::string::npos) && (head.find(modeco) != std::string::npos)){validbam = 1;}
            if (validbam == 1) {filedb[sample] = bamadjnodup;}
        }
        
		if (! fileExists(bamadjnodup))
        {
            if (! fileExists(bamadj)) {continue;}
            string cmd = v_samtools + " view -H " + bamadj;
            string head = GetStdoutFromCommand(cmd.c_str());
            int validbam = 0;
            if ((head.find("hla-mapper") != std::string::npos) && (head.find(modeco) != std::string::npos)){validbam = 1;}
            if (validbam == 1) {filedb[sample] = bamadj;}
        }
    }
    
    string v_output_map = v_output;
    v_output = v_output + "/ncopy/";
 
    
    
    
    if (filedb.size() == 0)
    {
        v_message = "The list of BAM files is empty!";
        warnings.push_back (v_message);
        return;
    }
    v_message = " > Processing " + to_string(filedb.size()) + " BAM files.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    debug_message("Loading bams - end");


	for (auto item : filedb)
	{
		string sample = item.first;
		string file = item.second;
		ensure_bam_is_indexed(file, " > Indexing BAM for " + sample);
	}


    
    debug_message("Loading targets and references - start");

    map <string,string> targetsdb;
	boost::split(v_gene_list,v_genes,boost::is_any_of(","));
    
	for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
	{
		if (*i ==  "") {continue;}
		
		string gene = *i;
		string bed = v_db + "/ncopy/bed/" + gene + ".CDS.bed";
		
		if (v_exome == 1)
		{
			string test = v_db + "/ncopy/bed/" + gene + ".exome.bed";
			if (fileExists(test)) {bed = test;}
		}

        if (v_customize == 1)
        {
            string test = v_output_map + "/customize/" + gene + ".ncopy.bed";
			if (fileExists(test)) {bed = test;}
            if (! fileExists(test)) {bed = "";}
        }
		
		if (! fileExists(bed)) {continue;}
		if (bed == "") {continue;}

		debug_message("Loading targets for " + gene);
		
		ifstream targets(bed.c_str());
		for( std::string line; getline( targets, line ); )
		{
			if (line == "") {continue;}
			if (line.substr(0,1) == "#") {continue;}
			vector <string> data;
			boost::split(data,line,boost::is_any_of("\t"));
			targetsdb[gene].append("," + data[0] + ":" + data[1] + "-" + data[2]);
		}
		targets.close();
	}
	
	

	string reference = "";
    if (v_reference_name != "") {reference = v_reference_name;}

    v_message = " > Evaluating " + to_string(targetsdb.size()) + " genes.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = " > Using " + reference + " as a reference.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    debug_message("Loading targets and references - end");

    
    



    debug_message("Loading thresholds - start");
    map <string,float> thresh_1;
    map <string,float> thresh_2;
    map <string,float> thresh_3;
    map <string,float> thresh_4;
    
    ifstream thre(thresholds.c_str());
    for( std::string line; getline( thre, line ); )
    {
        if (line == "") {continue;}
		if (line.substr(0,1) == "#") {continue;}
        vector <string> data;
        boost::split(data,line,boost::is_any_of("\t"));
        thresh_1[data[0]] = stof(data[1]);
        thresh_2[data[0]] = stof(data[2]);
        thresh_3[data[0]] = stof(data[3]);
        thresh_4[data[0]] = stof(data[4]);
    }
    thre.close();
    debug_message("Loading thresholds - end");
    



    map <pair<string,string>,float> copyresults;
    map <pair<string,string>,int> hetcounts;




  map <pair<string,string>,string> depth_values_list;

  if ((v_exome == 0) || (v_exome == 1))
  {
        debug_message("Evaluating depth of coverage - start");
        for( std::vector<string>::const_iterator i = v_gene_list.begin(); i != v_gene_list.end(); ++i)
		{
			if (*i ==  "") {continue;}
            
			string gene = *i;
			
			if (targetsdb.find(gene) == targetsdb.end()) {continue;}

            v_message = " > Processing " + gene + " ...";
            screen_message (screen_size, 0, v_message, 1, v_quiet);

            vector <string> regions;
            string subtext = targetsdb[gene].substr(1);
            boost::split(regions,subtext,boost::is_any_of(","));

            
            ThreadPool pool(stoi(v_threads));
            std::vector< std::future<int> > results;
            int loop = 1;
            
            for (auto file : filedb)
            {
               
                results.emplace_back(
                pool.enqueue([loop,file,gene,regions,&depth_values_list,mincov,mindepthratio,&hetcounts,&copyresults]
//                pool.enqueue([loop,file,gene,regions,mincov,mindepthratio,&hetcounts,&copyresults,&depth_values_list]
                {
                
                    if (file.second == "") {return 1;}
                    string sample = file.first;
                    float sum = 0;
                    int hetcount = 0;
                    int hetvalid = 0;

                    for (auto region : regions)
                    {
                        if (region == "") {continue;}
                        string v_cmd = v_samtools + " coverage --ff SECONDARY,DUP -q 1 -r " + region + " " + file.second;
                        string depth = GetStdoutFromCommand(v_cmd);
                        
                        if (depth == "") {
                            depth = GetStdoutFromCommand(v_cmd);
                        }
                        if (depth == "") {
                            depth = GetStdoutFromCommand(v_cmd);
                        }

                        vector <string> data;
                        boost::split(data,depth,boost::is_any_of("\n"));
                        if (data.size() < 1) {return 1;}
                        
                        int index = 0;
                        for (auto item : data)
                        {
                            if (item.find("startpos") == std::string::npos)
                            {
                                break;
                            }
                            index++;
                        }
                        
                        vector <string> fields;
                        boost::split(fields,data[index],boost::is_any_of("\t"));
    
                        if (fields.size() >= 6) {
                            sum = sum + stof(fields[6]);

                            pair <string,string> key = make_pair(gene,sample);
                            mtx_ncopy.lock();
                            depth_values_list[key].append(";" + fields[6]);
                            mtx_ncopy.unlock();

                            if (stof(fields[6]) < mincov) {continue;}
                        }

                        
                        v_cmd = v_samtools + " mpileup --no-output-ends -r " + region + " --ff SECONDARY,DUP -q 1 " + file.second;
                        string pile = GetStdoutFromCommand(v_cmd);
                        if (pile == "")
                        {
                            pile = GetStdoutFromCommand(v_cmd);
                        }
                        if (pile == "")
                        {
                            pile = GetStdoutFromCommand(v_cmd);
                        }
                        
                        
                        boost::split(data,pile,boost::is_any_of("\n"));
                        for (auto pileline : data)
                        {
                            if (pileline == "") {continue;}
                            if (pileline.substr(0,1) == "[") {continue;}
                            vector <string> sub;
                            boost::split(sub,pileline,boost::is_any_of("\t"));
                            if (sub.size() > 3)
                            {
                                string cov = sub[3];
                                if ((cov == "") || (cov == "0")) {continue;}
                                
                                if (stof(cov) < mincov) {continue;}
                                hetvalid++;
                                std::transform(sub[4].begin(), sub[4].end(),sub[4].begin(), ::toupper);
                                string bases = sub[4];
                                if (bases.find("+") != std::string::npos) {continue;}
                                if (bases.find("-") != std::string::npos) {continue;}
                                boost::replace_all(bases , "^", "");
                                boost::replace_all(bases , "[", "");
                                boost::replace_all(bases , "]", "");
                                boost::replace_all(bases , "$", "");
                                boost::replace_all(bases , "A", ",A");
                                boost::replace_all(bases , "G", ",G");
                                boost::replace_all(bases , "C", ",C");
                                boost::replace_all(bases , "T", ",T");
                                
                                vector <string> nucs;
                                string subtext = bases.substr(1);
                                boost::split(nucs,subtext,boost::is_any_of(","));
                                map <string,float> freq;
                                for (auto nuc : nucs)
                                {
                                    freq[nuc]++;
                                }
                                
    
                                int valid = 0;
                                if ((freq["A"] / stof(cov)) >= mindepthratio) {valid++;}
                                if ((freq["T"] / stof(cov)) >= mindepthratio) {valid++;}
                                if ((freq["C"] / stof(cov)) >= mindepthratio) {valid++;}
                                if ((freq["G"] / stof(cov)) >= mindepthratio) {valid++;}
    
                                
                                if (valid >= 2)
                                {
                                    hetcount++;
                                }
                            }
                        }
                    }

                    if (hetvalid > 0) {
                        pair <string,string> key = make_pair(gene,sample);
                        mtx_ncopy.lock();
                        hetcounts[key] = hetcount;
                        mtx_ncopy.unlock();
                    }
                    
                    float depth = sum / float(regions.size());
                    pair <string,string> key = make_pair(gene,sample);


                    if (v_exome == 1) {
                        string list = depth_values_list[key];
                        vector <string> loop;
                        vector <float> values;
                        boost::split(loop,list,boost::is_any_of(";"));
                        for (auto item : loop)
                        {
                            if (item == "") {continue;}
                            values.push_back(stof(item));
                        }


                        depth = median(values);

                    }

                    mtx_ncopy.lock();
                    copyresults[key] = depth;
                    mtx_ncopy.unlock();
                    return 1;
                })
                );
                loop++;
            }
            for(auto && result: results){result.get();} // waiting for all threads
        }
        debug_message("Evaluating depth of coverage - end");

  }







    v_message = " > Writing tables and VCF ...";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    
    map <string,int> failed_samples;
    for (auto file : filedb)
    {
        if (file.second == "") {continue;}
        string sample = file.first;
        pair <string,string> key = make_pair(reference,sample);
        float ref = copyresults[key];
        if (ref < mincovref) {
            failed_samples[sample] = 1; 
                v_message = " > warning: sample " + sample + " failed - low coverage at the reference (" + to_string(ref) + ")";
                screen_message (screen_size, 0, v_message, 1, v_quiet);
        }
    }
   
    
    string v_out_depth = v_output + "/depth_values.txt";
    string v_out_ratios = v_output + "/ratio_values.txt";
    string v_out_cp = v_output + "/copy_numbers.txt";

    
    ofstream DEPTH;
    DEPTH.open (v_out_depth.c_str());
    ofstream RATIOS;
    RATIOS.open (v_out_ratios.c_str());
    ofstream CNS;
    CNS.open (v_out_cp.c_str());

    
    DEPTH << "SAMPLE";
    RATIOS << "SAMPLE";
    CNS << "SAMPLE\tGENE\tCOPY_NUMBER" << endl;
    
    for (auto item : targetsdb)
    {
        string gene = item.first;
        DEPTH << "\t" << gene;
        RATIOS << "\t" << gene;
    }
    DEPTH << endl;
    RATIOS << endl;
    


    map <string,float> sample_size;
    map <pair<string,int>,float> n_thresh;
    map <pair<string,string>,string> cn_data;

    
    for (auto file : filedb)
    {
        if (file.second == "") {continue;}
        string sample = file.first;
        
        pair <string,string> key = make_pair(reference,sample);
        float ref = 0;
        if (v_exome == 0) {ref = copyresults[key];}
        
        if (v_exome == 1) {
            string list = depth_values_list[key];
            vector <string> loop;
            vector <float> values;
            boost::split(loop,list,boost::is_any_of(";"));
            for (auto item : loop)
            {
                if (item == "") {continue;}
                values.push_back(stof(item));
            }

            ref = median(values);

        }
 
        
        
        DEPTH << sample;
        RATIOS << sample;
 
 
        for (auto item : targetsdb)
        {
            string gene = item.first;
            pair <string,string> key = make_pair(gene,sample);
            float ratio_depth = 0;
            float ratio_motif = 0;
            float ratio = 0;
            if (failed_samples.find(sample) != failed_samples.end())
            {
                DEPTH << "\tNA";
                RATIOS << "\tNA";
            }
            
            if (failed_samples.find(sample) == failed_samples.end())
            {
                
                float depthvalue = 0;
                if (v_exome == 0) {depthvalue = copyresults[key];}
                
                if (v_exome == 1) {
                    string list = depth_values_list[key];
                    vector <string> loop;
                    vector <float> values;
                    boost::split(loop,list,boost::is_any_of(";"));
                    for (auto item : loop)
                    {
                        if (item == "") {continue;}
                        values.push_back(stof(item));
                    }

                    depthvalue = median(values);

                }
                

                DEPTH << "\t" << depthvalue;
                ratio_depth = depthvalue / ref;
                ratio = ratio_depth;
                RATIOS << "\t" << ratio;
                sample_size[gene]++;
            }

            int cn = 0;
            if (ratio >= thresh_1[gene]) {cn = 1;}
            if (ratio >= thresh_2[gene]) {cn = 2;}
            if (ratio >= thresh_3[gene]) {cn = 3;}
            if (ratio >= thresh_4[gene]) {cn = 4;}
            
            if (failed_samples.find(sample) != failed_samples.end())
            {
                CNS << sample << "\t" << gene << "\tNA" << endl;
                pair <string,string> key = make_pair(sample,gene);
                cn_data[key] = "NA";
            }
            else {
                CNS << sample << "\t" << gene << "\t" << cn << endl;
                pair <string,int> key = make_pair(gene,cn);
                n_thresh[key]++;
                pair <string,string> key2 = make_pair(sample,gene);
                cn_data[key2] = to_string(cn);

            }
        }
        DEPTH << endl;
        RATIOS << endl;
    }
    DEPTH.close();
    RATIOS.close();
    CNS.close();
    
    


    
    
    string v_out_cp_table = v_output + "/copy_numbers.table.txt";
    ofstream TB;
    TB.open (v_out_cp_table.c_str());
    TB << "SAMPLE";
    for (auto item : targetsdb)
    {
        string gene = item.first;
        TB << "\t" + gene;
    }
    TB << endl;
    
    for (auto file : filedb)
    {
        if (file.second == "") {continue;}
        string sample = file.first;
        
        TB << sample;
        for (auto item : targetsdb)
        {
            string gene = item.first;
            pair <string,string> key = make_pair(sample,gene);
            TB << "\t" << cn_data[key];
        }
        TB << endl;
    }
    TB.close();
    

    
    string v_out_cp_pres = v_output + "/presence.table.txt";
    TB.open (v_out_cp_pres.c_str());
    TB << "SAMPLE";
    for (auto item : targetsdb)
    {
        string gene = item.first;
        TB << "\t" + gene;
    }
    TB << endl;
    
    for (auto file : filedb)
    {
        if (file.second == "") {continue;}
        string sample = file.first;
        
        TB << sample;
        for (auto item : targetsdb)
        {
            string gene = item.first;
            pair <string,string> key = make_pair(sample,gene);
            if (cn_data[key] == "NA") {TB << "\t" << cn_data[key];}
            if (cn_data[key] != "NA") {
                int value = stoi(cn_data[key]);
                if (value == 0) {TB << "\t0";}
                if (value > 0) {TB << "\t1";}
            }
       }
        TB << endl;
    }
    TB.close();
    

 
    debug_message("Building plots - start");

    v_message = " > Building plots ...";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    
    string plotR = v_db + "/ncopy/plot_1gene.R";
    if (! fileExists(plotR)) {
        v_message = "There is something wrong with this hla-mapper database!";
        warnings.push_back (v_message);
        main_ncopy();
        return;
    }
    string script_one;
    ifstream plot(plotR.c_str());
    for( std::string line; getline( plot, line ); )
    {
        script_one.append("\n" + line);
    }
    plot.close();



    for (auto item : targetsdb)
    {
        string gene = item.first;
        
        string v_plotdb = v_output + "/plots/" + gene + "_plot_db.txt";
        ofstream DB;
        DB.open (v_plotdb.c_str());
        DB << "Sample\tGene\tRatio\tHeterozygosis\tOrder" << endl;
        
        map <float,string> ordered_results;
        for (auto file : filedb)
        {
            if (file.second == "") {continue;}
            string sample = file.first;

            if (failed_samples.find(sample) != failed_samples.end()) {continue;}
            
            pair <string,string> key = make_pair(gene,sample);
            pair <string,string> key2 = make_pair(reference,sample);
 
            float depth_ref = copyresults[key2];
            float depth_ratio = copyresults[key] / depth_ref;

            float ratio = depth_ratio;
            
            string hetdata = "";
            if (hetcounts.find(key) == hetcounts.end()) {hetdata = "heterozygosis: unknown";}
            if (hetcounts.find(key) != hetcounts.end())
            {
                if (hetcounts[key] == 0) {hetdata = "heterozygosis: unknown";}
                if ((hetcounts[key] <= 2) && (hetcounts[key] > 0)) {hetdata = "heterozygosis: yes (1-2)";}
                if ((hetcounts[key] > 2) && (hetcounts[key] > 0)) {hetdata = "heterozygosis: yes (>2)";}
            }
            
            ordered_results[ratio].append(";" + sample + "\t" + gene + "\t" + to_string(ratio) + "\t" + hetdata);
        }

        int count = 1;
        for (auto iter : ordered_results)
        {
            string line = iter.second;
            vector <string> lines;
            string subtext = line.substr(1);
            boost::split(lines,subtext,boost::is_any_of(";"));
            for (auto sub : lines)
            {
                DB << sub << "\t" << count << endl;
                count++;
            }
        }
        DB.close();
        
        string scriptgene = script_one;;

        string obs = "Produced by hla-mapper";
        
        boost::replace_all(scriptgene, "#GENE", gene);
        boost::replace_all(scriptgene, "#SEC", "NA");
        boost::replace_all(scriptgene, "#PATH", v_output + "/plots/");
        boost::replace_all(scriptgene, "#FILE", gene + "_plot_db.txt");
        boost::replace_all(scriptgene, "#THR1", to_string(thresh_1[gene]));
        boost::replace_all(scriptgene, "#THR2", to_string(thresh_2[gene]));
        boost::replace_all(scriptgene, "#THR3", to_string(thresh_3[gene]));
        boost::replace_all(scriptgene, "#THR4", to_string(thresh_4[gene]));
        boost::replace_all(scriptgene, "#REF", reference);
        boost::replace_all(scriptgene, "#CAP",    obs);
        
        string plotfile = v_output + "/plots/" + gene + ".R";
        ofstream PLOTRout;
        PLOTRout.open (plotfile.c_str());
        PLOTRout << scriptgene;
        PLOTRout.close();
        string cmd = "Rscript " + plotfile;
        v_system_out = GetStdoutFromCommand(cmd);
        
    }
    debug_message("Building plots - end");

    
    v_message = " > Analysis complete.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "Analysis complete. Review plots in output folder to evaluate thresholds.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
     
     
}
    
   

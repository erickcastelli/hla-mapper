//  hla-mapper
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br


#include <iostream>
#include <cstdio>
#include <stdlib.h>
#include <stdio.h>
#include <cstdlib>
#include <fstream>
#include <vector>
#include <map>
#include <boost/algorithm/string.hpp>
#include <thread>
#include <pwd.h>
#include <filesystem>


#include <sys/ioctl.h> //for screen_size
#include <stdio.h> //for screen_size
#include <unistd.h> //for screen_size


#include "external.hpp"
#include "setup.hpp"
#include "functions.hpp"
#include "map.hpp"
#include "preselect.hpp"
#include "ncopy.hpp"
#include "genotype.hpp"
#include "snp.hpp"
#include "customize.hpp"
#include "update.hpp"


using namespace std;
namespace fs = std::filesystem;

//Program identification
string Program_name = "hla-mapper";
string Program_company = "GeMBio.Unesp";
string Program_version = "5.0b";
string Program_author = "Erick C. Castelli";
string Program_date = "Dec 10th 20026";
string Program_website = "https://github.com/erickcastelli/hla-mapper";
string dbengine = "engine:hla-mapper5:1";


auto clock_start = std::chrono::steady_clock::now();


// max threads
int v_concurentThreadsSupported = std::thread::hardware_concurrency() / 2;
string v_threads = std::to_string(v_concurentThreadsSupported);


// memory
unsigned long v_memory = getTotalSystemMemory() / long(1024) / long(1024) / long(1024);



// Internal variables
int maxthreads = 20;
string ostype = "";
int screen_size = 80;
string v_message = "";
vector<string> warnings;
int v_quiet = 0;
string configfile = "";
string homedir = "";

int v_debug = 0; // defines the debug mode


map <string,int> samtools_versions;
map <string,int> bwa_versions;
map <string,int> whats_versions;
map <string,int> hapcut_versions;
map <string,int> freebayes_versions;
map <string,int> bcf_versions;
map <string,int> minimap_versions;
map <string,int> star_versions;
map <string,int> abra_versions;


//Main parameters
string v_output = "";
string v_db = "";
string v_r0 = "";
string v_r1 = "";
string v_r2 = "";
string v_hg38_reference = "";
string v_bam = "";
string v_sample = "";
string v_pattern = "";
string v_map_type = "";
string v_vcf = "";
string v_custom_path = "";
string v_alignment = "";

int v_exome = 0;
int v_rna = 0;
int v_nanopore = 0;
int v_customize = 0;
int v_rnaseq = 0;
int v_callint = 0;
int v_verbose = 0;
int v_skip_unmapped = 0;
int v_do_plots = 0;
int usechr = 0;
int v_skiptyping = 1;
int v_mhc = 0;
int v_chr6 = 0;
int v_full = 0;
int v_exons = 0;
int v_cds = 1;
int v_intron = 0;
int v_update_call = 0;
int v_call_genotype = 0;
int v_phase = 1;
int v_continue = 0;
int v_join = 0;
int v_alpha = 6;
float v_beta = 0.9;
float v_gamma = 0.2;
float v_delta = 0.2;
int v_lowcov = 0;
int v_indel_realign = 1;
int v_secondary = 0;
int v_maxsamples = 10;
int v_overlap = 3;
int v_mindepth = 10;
float v_depthprop = 0.25;
int v_help = 0;
int v_use_gatk = 0;
int v_gvcf = 0;
int v_edgetrim = 0;
int v_clair = 0;

string v_bwa = "";
string v_samtools = "";
string v_whats = "";
string v_hapcut = "";
string v_extracthairs = "";
string v_freebayes = "";
string v_gatk = "";
string v_bcftools = "";
string v_bed = "";
string v_minimap = "";
string v_star = "";
string v_abra = "";
string v_clair_model = "";




string v_system_out = "";
string v_command;

string v_regions = "";

// Internal configuration
int v_size = 50;
double v_tolerance = 0.05; // tolerance
double v_mtrim_error = 0.1f; // error limit (mtrim)
int v_buffer = 1000000;
int motif_size = 30;
double read_mean_size;
int downsampling = 100;
int v_alleles = 100;
string v_sample_list = "";
string v_reference_name = "TNF";
string v_target;
int v_split = 10000;
int v_timeout = 0;
string freebayes_parameters = "";

// internal variables
string v_genes = ""; // list of genes avaliable
map <string,int> position_hg38;
map <string,string> chr_hg38;
map <string,string> chr_size_hg38;
vector<string> v_gene_list;
map <string,int> gene_opt_start;
map <string,int> gene_opt_end;
map <string,string> gene_adj;

//db variables
map <string, int> sequence_size_r1;
map <string, int> sequence_size_r2;
map <pair<string,string>, int> sequence_list_r1;
map <pair<string,string>, int> sequence_list_r2;
map <pair<string,string>, int> sequence_address;




bool isOutputPathSafe(const fs::path& raw_path) {
    if (raw_path.empty()) {
        return false;
    }

    std::error_code ec;
    fs::path canonical_path = fs::weakly_canonical(fs::absolute(raw_path, ec), ec);
    if (ec) {
        return false;
    }

    if (canonical_path == canonical_path.root_path()) {
        return false;
    }

    static const std::vector<fs::path> protected_subtrees = {
        "/bin",
        "/boot",
        "/dev",
        "/etc",
        "/lib",
        "/lib32",
        "/lib64",
        "/libx32",
        "/proc",
        "/root",
        "/run",
        "/sbin",
        "/sys",
        "/usr",
        "/var/lib",
        "/var/log",
        "/var/run"
    };

    auto is_same_or_subpath = [](const fs::path& target, const fs::path& base) -> bool {
        auto rel = target.lexically_relative(base);
        return !rel.empty() && rel.native()[0] != '.';
    };

    for (const auto& protected_dir : protected_subtrees) {
        std::error_code sys_ec;
        fs::path canonical_protected = fs::weakly_canonical(protected_dir, sys_ec);
        const fs::path& target_to_check = sys_ec ? protected_dir : canonical_protected;

        if (canonical_path == target_to_check || is_same_or_subpath(canonical_path, target_to_check)) {
            return false;
        }
    }

    static const std::vector<fs::path> protected_exact_dirs = {
        "/home",
        "/media",
        "/mnt",
        "/opt",
        "/srv",
        "/tmp",
        "/var",
        "/var/tmp"
    };

    for (const auto& exact_dir : protected_exact_dirs) {
        std::error_code sys_ec;
        fs::path canonical_exact = fs::weakly_canonical(exact_dir, sys_ec);
        const fs::path& target_to_check = sys_ec ? exact_dir : canonical_exact;

        if (canonical_path == target_to_check) {
            return false;
        }
    }

    if (const char* home_env = std::getenv("HOME")) {
        std::error_code home_ec;
        fs::path canonical_home = fs::weakly_canonical(fs::path(home_env), home_ec);
        if (!home_ec && canonical_path == canonical_home) {
            return false;
        }
    }

    return true;
}





bool isSamtoolsVersionAtLeast(const std::string& samtoolsPath, const std::string& minVersionStr) {
    int reqMajor = 0;
    int reqMinor = 0;
    if (std::sscanf(minVersionStr.c_str(), "%d.%d", &reqMajor, &reqMinor) < 1) {
        return false; 
    }

    std::string command = "\"" + samtoolsPath + "\" --version 2>&1";
    std::string output;
    std::array<char, 128> buffer;
    
    FILE* pipe = popen(command.c_str(), "r");
    if (!pipe) {
        return false; // Failed to execute command
    }

    while (fgets(buffer.data(), buffer.size(), pipe) != nullptr) {
        output += buffer.data();
    }
    pclose(pipe);

    size_t pos = output.find("Version: ");
    if (pos != std::string::npos) {
        pos += 9; 
    } else {
        size_t current_pos = output.find("samtools ");
        pos = std::string::npos; 
        
        while (current_pos != std::string::npos) {
            if (current_pos + 9 < output.length() && std::isdigit(static_cast<unsigned char>(output[current_pos + 9]))) {
                pos = current_pos + 9;
                break;
            }
            current_pos = output.find("samtools ", current_pos + 1);
        }
    }

    if (pos == std::string::npos) {
        return false; 
    }

    int gotMajor = 0;
    int gotMinor = 0;
    if (std::sscanf(output.c_str() + pos, "%d.%d", &gotMajor, &gotMinor) >= 2) {
        if (gotMajor > reqMajor) return true;
        if (gotMajor == reqMajor && gotMinor >= reqMinor) return true;
    }

    return false;
}



void main_help(void)
{
    screen_message (screen_size, 0, "", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);

    v_message = "Program:  " + Program_name;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Version:  " + Program_version + ", " + Program_date;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    screen_message (screen_size, 0, "Author:   Erick C. Castelli <erick.castelli@unesp.br>", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    screen_message (screen_size, 0, "Usage:    hla-mapper <command> [options]", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    screen_message (screen_size, 0, "Commands:  setup       Configure hla-mapper", 1, v_quiet);
    screen_message (screen_size, 0, "           map         Map/align sequence reads", 1, v_quiet);
    screen_message (screen_size, 0, "           customize   Optimize motifs for specific datasets", 1, v_quiet);
    screen_message (screen_size, 0, "           ncopy       Detect HLA gene copy number variations", 1, v_quiet);
    screen_message (screen_size, 0, "           genotype    Call HLA alleles and variants", 1, v_quiet);
    screen_message (screen_size, 0, "           snps        Call variants without HLA allele assignment", 1, v_quiet);
    screen_message (screen_size, 0, "           select      Pre-filter HLA-like sequences from input data", 1, v_quiet);
    screen_message (screen_size, 0, "           database    Update the database to a new IPD-IMGT/HLA version", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
 	screen_message (screen_size, 0, "Use 'hla-mapper <command>' for detailed options of each command.", 1, v_quiet);
 	screen_message (screen_size, 0, "Example: 'hla-mapper map'", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    return;
}




void load_config (void)
{
	ifstream config(configfile.c_str());
	if (config)
	{
		for( std::string line; getline( config, line ); )
		{
			line.erase(std::remove(line.begin(), line.end(), '\n'), line.end());
			vector<string> v_set;
			boost::split(v_set,line,boost::is_any_of("="));
			if (v_set[0] == "bwa") {v_bwa = v_set[1];}
			if (v_set[0] == "samtools") {v_samtools = v_set[1];}
			if (v_set[0] == "db") {v_db = v_set[1] + "/";}
			if (v_set[0] == "whatshap") {v_whats = v_set[1];}
			if (v_set[0] == "freebayes") {v_freebayes = v_set[1];}
			if (v_set[0] == "bcftools") {v_bcftools = v_set[1];}
            if (v_set[0] == "minimap2") {v_minimap = v_set[1];}
            if (v_set[0] == "star") {v_star = v_set[1];}
			if (v_set[0] == "hapcut2") {v_hapcut = v_set[1];}
			if (v_set[0] == "extractHAIRs") {v_extracthairs = v_set[1];}
			if (v_set[0] == "abra2") {v_abra = v_set[1];}
			if (v_set[0] == "gatk") {v_gatk = v_set[1];}
		}
	}
	config.close();
    return;
}



int main(int argc, const char * argv[]) {
    
    #if defined (__linux__)
        ostype = "linux";
    #endif
    #if defined (__APPLE__)
        ostype = "mac";
    #endif
    
    struct winsize w;
    ioctl(STDOUT_FILENO, TIOCGWINSZ, &w);
    screen_size = w.ws_col;
    
    
    if (stoi(v_threads) < 1) {v_threads = "2";}
    if (stoi(v_threads) > 20) {v_threads = to_string(maxthreads);}
    
    
    // tested program versions
    samtools_versions["1.21"] = 1;

    bwa_versions["0.7.17"] = 1;
    bwa_versions["0.7.19"] = 1;

    minimap_versions["2.28"] = 1;
    minimap_versions["2.31"] = 1;

    freebayes_versions["v1.3.8"] = 1;
    freebayes_versions["v1.3.10"] = 1;

    bcf_versions["1.20"] = 1;
    bcf_versions["1.21"] = 1;

	abra_versions["2.24"] = 1;

    whats_versions["2.4"] = 1;
    whats_versions["2.8"] = 1;
 
	hapcut_versions["v1.3.4"] = 1;

	star_versions["2.7.11a"] = 1;
    star_versions["2.7.11b"] = 1;
    star_versions["2.7.10b"] = 1;
	
	
	homedir = getpwuid(getuid())->pw_dir;
    configfile = homedir + "/.hla-mapper5";

    
    if (fileExists(configfile))
    {
        load_config();
    }
    else
    {
        cout << endl << endl;
        cout << endl << endl;
        cout << "Apparently, this is the first time you have run hla-mapper." << endl;
        cout << "Starting configuration ..." << endl;
        main_setup();
        return 0;
    }
    

 
    string check_programs = "";
    if (! fileExists(v_bwa)) {check_programs.append("BWA was not configured or not detected.\n");}
    if (! fileExists(v_minimap)) {check_programs.append("Minimap2 was not configured or not detected.\n");}
    if (! fileExists(v_samtools)) {check_programs.append("Samtools was not configured or not detected.\n");}
    if (! fileExists(v_bcftools)) {check_programs.append("Bcftools was not configured or not detected.\n");}
    if (! fileExists(v_freebayes)) {check_programs.append("Freebayes was not configured or not detected.\n");}
    if (! fileExists(v_star)) {check_programs.append("Freebayes was not configured or not detected.\n");}
    if (! fileExists(v_whats)) {check_programs.append("WhatsHap was not configured or not detected.\n");}
    if (! fileExists(v_hapcut)) {check_programs.append("HAPCUT2 was not configured or not detected.\n");}
    if (! fileExists(v_extracthairs)) {check_programs.append("HAPCUT2 was not configured or not detected.\n");}
    if (! fileExists(v_abra)) {check_programs.append("ABRA2 was not configured or not detected.\n");}
    if (! fileExists(v_db)) {check_programs.append("The hla-mapper database was not configured or not detected.\n");}

    if (! isSamtoolsVersionAtLeast(v_samtools, "1.21")) { 
        cout << endl;
        cout << "The samtools version is not compatibl with hla-mapper." << endl;
        cout << "Please update it." << endl;
        return 0;
    }


   
    if (check_programs != "")
    {
        cout << endl;
        cout << "\033[1mYou should run 'hla-mapper setup'\033[0m" << endl;
        cout << check_programs << endl;
        main_setup();
        cout << endl;
        return 0;        
    }


    
    int command_ok = 1;
    map <string,int> commands_available;
    commands_available["map"] = 1;
    commands_available["ncopy"] = 1;
    commands_available["genotype"] = 1;
    commands_available["genotypes"] = 1;
    commands_available["snp"] = 1;
    commands_available["snps"] = 1;
    commands_available["setup"] = 1;
    commands_available["select"] = 1;
    commands_available["customize"] = 1;
    commands_available["update"] = 1;
    commands_available["database"] = 1;
    
    
    
    
    if (argc > 2)
    {
       
       string str = argv[1];
       if (commands_available.find(str) == commands_available.end()) {
       		v_message = "Unknown command: "+ str;
                warnings.push_back(v_message);
                command_ok = 0;
       }
       
       int a;
       for (a = 2; a < argc; a++)
       {
           string str = argv[a];
           
           
           if (str == "--quiet")
           {
               v_quiet= 1;
               continue;
           }
			
           else if (str == "--gatk")
           {
               v_use_gatk = 1;
               continue;
           }
           	
           else if (str == "--gvcf")
           {
               v_use_gatk = 1;
               v_gvcf = 1;
               continue;
           }
		   
		else if (str =="-r0")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_r0 = argv[b];
               if (! fileExists(v_r0))
               {
                   v_message = "Invalid r0: " + v_r0;
                   warnings.push_back(v_message);
                   command_ok = 0;
               }
               continue;
           }

           
           else if (str == "-r1")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_r1 = argv[b];
               if (! fileExists(v_r1))
               {
                   v_message = "Invalid r1: " + v_r1;
                   warnings.push_back(v_message);
                   command_ok = 0;
               }
               continue;
           }


           else if (str == "-r2")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_r2 = argv[b];
               if (! fileExists(v_r2))
               {
                   v_message = "Invalid r2: " + v_r2;
                   warnings.push_back(v_message);
                   command_ok = 0;
               }
               continue;
           }

            else if (str == "-hg38")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_hg38_reference = argv[b];
               if (! fileExists(v_hg38_reference))
               {
                   v_message = "Invalid reference " + v_hg38_reference;
                   warnings.push_back(v_message);
                   command_ok = 0;
               }
			   continue;
           }


           else if (str == "-bam")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_bam = argv[b];
               if (! fileExists(v_bam))
               {
                   v_message = "Invalid bam: " + v_bam;
                   warnings.push_back(v_message);
                   command_ok = 0;
               }
               continue;
           }
		   

           else if (str == "--rna")
           {
               v_rna = 1;
               v_exome = 0;
			   v_nanopore = 0;
               v_tolerance = 0.05f;
               v_mtrim_error = 0.08f;
               continue;
           }

           else if (str == "--exome")
           {
               v_exome = 1;
			   v_nanopore = 0;
			   v_full = 0;
               v_tolerance = 0.05f;
               v_mtrim_error = 0.2f;
			   v_beta = 0.95;
               continue;
           }
		   
		   	else if (str == "--nanopore")
           	{
			    v_nanopore = 1;
			    v_rna = 0;
			    v_skiptyping = 1;
			    v_tolerance = 0.05f;
                v_mtrim_error = 0.10f;
			    v_beta = 0.7;
			    v_gamma = 0.25;
                continue;
           }

           	else if (str == "--customize")
           {
			    v_customize = 1;
                continue;
           }

           	else if (str == "--customized")
           {
			   v_customize = 1;
			   v_cds = 0;
               continue;
           }
           
           	else if (str == "--customize")
           {
			   v_customize = 1;
			   v_cds = 0;
               continue;
           }

           else if (str == "--lowcov")
           {
			   v_nanopore = 0;
			   v_rna = 0;
			   v_skiptyping = 1;
			   v_tolerance = 0.05f;
               v_mtrim_error = 0.08f;
			   v_beta = 0.7;
			   v_lowcov = 1;
			   v_alpha = 6;
			   v_gamma = 0.2;
               continue;
           }
           
            else if (str == "--help")
           {
			   v_help = 1;
               continue;
           }

           else if (str == "--ion")
           {
			   v_nanopore = 0;
			   v_tolerance = 0.1f;
               v_mtrim_error = 0.15f;
               continue;
           }
		   
		   else if (str == "--illumina")
           {
			   v_nanopore = 0;
			   v_tolerance = 0.05;
               v_mtrim_error = 0.8f;
               continue;
           }

	   
		   else if (str == "-tolerance")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_tolerance  = stod(argv[b]);
               continue;
           }
		   
		   else if (str == "-gamma")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_gamma  = stod(argv[b]);
               continue;
           }
		   
		   else if (str == "-delta")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_delta  = stod(argv[b]);
               continue;
           }
		   
		    else if (str == "-depthprop")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_depthprop  = stod(argv[b]);
               continue;
           }
		   
		   else if (str == "-alleles")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_alleles  = stoi(argv[b]);
               continue;
           }

		   else if (str == "-timeout")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_timeout  = stoi(argv[b]);
               continue;
           }
		   
		   else if (str == "-alpha")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_alpha = stoi(argv[b]);
               continue;
           }
		   
		   else if (str == "-beta")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_beta  = stod(argv[b]);
               continue;
           }
		   
           else if (str == "-error")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_mtrim_error = stod(argv[b]);
               continue;
           }
		   
		   else if (str == "-downsample")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               downsampling  = stoi(argv[b]);
               if (downsampling < 50) {downsampling = 50;}
               continue;
           }


		   else if (str == "-maxsamples")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_maxsamples = stoi(argv[b]);
               if (v_maxsamples < 1) {v_maxsamples = 1;}
               continue;
           }
		   
		   else if (str == "-mindepth")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_mindepth = stoi(argv[b]);
               if (v_mindepth < 5) {v_mindepth = 5;}
               continue;
           }

           	else if (str == "-edgetrim")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_edgetrim = stoi(argv[b]);
               if (v_edgetrim < 0) {v_edgetrim = 0;}
               continue;
           }

		   else if (str == "-overlap")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_overlap = stoi(argv[b]);
               if (v_overlap < 1) {v_overlap = 1;}
               continue;
           }

           else if (str == "-output")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_output  = argv[b];
               char last_ch = v_output.back();
               char ch = '/';
               if (last_ch != ch)
               {
                   v_output = v_output + "/";
               }
               if (! isOutputPathSafe(v_output))
               {
                    v_message = "Invalid output: " + v_output;
                    warnings.push_back(v_message);
                    command_ok = 0;
               }
               continue;
           }


           else if (str == "-model")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_clair_model = argv[b];
               char last_ch = v_clair_model.back();
               char ch = '/';
               if (last_ch != ch)
               {
                   v_clair_model = v_clair_model+ "/";
               }
               continue;
           }


            else if (str == "-alignment")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_alignment  = argv[b];
               continue;
           }
		   
            else if (str == "-custom")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_custom_path  = argv[b];
               char last_ch = v_output.back();
               char ch = '/';
               if (last_ch != ch)
               {
                   v_custom_path = v_custom_path + "/";
               }
               v_customize = 1;
               continue;
           }
		   
		   else if (str == "-regions")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_regions  = argv[b];
               char last_ch = v_regions.back();
               char ch = '/';
               if (last_ch != ch)
               {
                   v_regions = v_regions + "/";
               }
               continue;
           }
           
           else if (str == "-sample")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_sample  = argv[b];
               if (v_sample != "") {v_sample = v_sample + "_";}
               continue;
           }

           else if (str == "-vcf")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_vcf  = argv[b];
               continue;
           }

           else if (str == "-pattern")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_pattern  = argv[b];
               continue;
           }

           else if (str == "--genotype")
           {
               v_call_genotype = 1;
               continue;
           }

           else if (str == "--clair3")
           {
               v_clair = 1;
               v_nanopore = 1;
               continue;
           }


           else if (str == "--skip_unmapped")
           {
               v_skip_unmapped = 1;
               continue;
           }
		   
		   else if (str == "--skip_unmap")
           {
               v_skip_unmapped = 1;
               continue;
           }
		   
		   else if (str == "--skip_phasing")
           {
               v_phase = 0;
               continue;
           }
		   
		   else if (str == "--skip_indel_realign")
           {
               v_indel_realign = 0;
               continue;
           }
		   
		   
		   else if (str == "--continue")
           {
               v_continue = 1;
               continue;
           }
		   
		   else if (str == "--join")
           {
               v_join = 1;
			   v_continue = 1;
               continue;
           }
		   
		   else if (str == "--plots")
           {
               v_do_plots = 1;
               continue;
           }
		   
           else if (str == "--plot")
           {
               v_do_plots = 1;
               continue;
           }

           else if (str == "--debug")
           {
               v_debug = 1;
               continue;
           }

           else if (str == "--verbose")
           {
               v_verbose = 1;
               continue;
           }

           else if (str == "--mhc")
           {
               v_mhc = 1;
			   v_chr6 = 0;
               continue;
           }

           else if (str == "--MHC")
           {
               v_mhc = 1;
			   v_chr6 = 0;
			   v_full = 0;
               continue;
           }
		   
		   else if (str == "--chr6")
           {
               v_chr6 = 1;
			   v_mhc = 0;
			   v_full = 0;
               continue;
           }
		   
		   else if (str == "--secondary")
           {
               v_secondary = 1;
               continue;
           }
		   
		   
		   
           else if (str == "-threads")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_threads  = argv[b];
               if (std::stoi(v_threads) < 1) {v_threads = "2";}
			   if (std::stoi(v_threads) > maxthreads) {v_threads = to_string(maxthreads);}
               continue;
           }
		   
		   else if (str == "-split")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_split  = stoi(argv[b]);
               continue;
           }
		   
		   else if (str == "--skip_adjust")
           {
               v_skiptyping = 1;
               continue;
           }
           
           else if (str == "--adjust")
           {
               v_skiptyping = 0;
               continue;
           }
		   
           else if (str == "--adjustment")
           {
               v_skiptyping = 0;
               continue;
           }
            
           else if (str == "--adjustments")
           {
               v_skiptyping = 0;
               continue;
           }

		   else if (str == "--skip_adjustment")
           {
               v_skiptyping = 1;
               continue;
           }
		   
		   else if (str == "--skip_adjustments")
           {
               v_skiptyping = 1;
               continue;
           }
		   
           else if (str == "--full")
           {
               v_mhc = 0;
			   v_chr6 = 0;
			   v_full = 1;
               continue;
           }
		   
		
		else if (str == "-reference")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_reference_name  = argv[b];
               int subtest = 0;

               if (v_reference_name == "TNF") {subtest = 1;}
               if (v_reference_name == "HLA-G") {subtest = 1;}
               if (v_reference_name == "HLA-E") {subtest = 1;}
               if (v_reference_name == "HLA-A") {subtest = 1;}
               if (v_reference_name == "HLA-B") {subtest = 1;}
               if (v_reference_name == "HLA-C") {subtest = 1;}
 
               if (subtest == 0)
               {
                   v_message = "Invalid reference: " + v_reference_name;
                   warnings.push_back(v_message);
                   command_ok = 0;
               }
               continue;
           }
		   
		   else if (str == "-bed")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_bed = argv[b];
               if (! fileExists(v_bed))
               {
                   v_message = "Invalid bed file: " + v_bed;
                   warnings.push_back(v_message);
                   command_ok = 0;
               }
               continue;
           }
		   
		   
		   else if (str == "--exons")
           {
               v_exons = 1;
               v_cds = 0;
               continue;
           }
		   
		   else if (str == "--exon")
           {
               v_exons = 1;
               v_cds = 0;
               continue;
           }
		   
		   else if (str == "--cds")
           {
               v_exons = 0;
               v_cds = 1;
               continue;
           }
		   
		   else if (str == "--intron" || str == "--introns")
           {
               v_exons = 0;
               v_cds = 0;
			   v_intron = 1;
               continue;
           }
		   
		   else if (str == "-target")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_target  = argv[b];
               continue;
           }
		   
		   else if (str == "-targets")
           {
               int b = a + 1;
               if (b > (argc-1)) {continue;}
               string test = argv[b];
               if (test.substr(0,1) == "-") {continue;}
               v_target  = argv[b];
               continue;
           }
		   
		   else if ((str == "--update_calls") || (str == "--update_call"))
           {
               v_update_call = 1;
               continue;
           }
		   
 	
           else
           {
                if (str.substr(0,1) == "-") {
                    v_message = "Unknown option: " + str;
                    warnings.push_back(v_message);
                    command_ok = 0;
                }
           }
       }
    }

   
      
    
    if (argc == 1)
    {
        main_help();
 
        if (warnings.size() > 0)
        {
            v_message = "Warning:  " + warnings[0];
            screen_message (screen_size, 0, v_message, 1, v_quiet);
        }
        if (warnings.size() > 1)
        {
            for(int a = 1; a < warnings.size(); a++)
                v_message = "          " + warnings[a];
                screen_message (screen_size, 0, v_message, 1, v_quiet);
        }
        screen_message (screen_size, 0, "", 1, v_quiet);
  
        return (0);
    }
    
    
    
 
    if (command_ok == 0)
    {
        string str = argv[1];
        main_help();
        if (warnings.size() > 0)
        {
            screen_message (screen_size, 0, "", 1, v_quiet);
            v_message = "Warning:  " + warnings[0];
            screen_message (screen_size, 0, v_message, 1, v_quiet);
        }
        if (warnings.size() > 1)
        {
            for (int a = 1; a < warnings.size(); a++) {
                v_message = "          " + warnings[a];
                screen_message (screen_size, 0, v_message, 1, v_quiet);
            }
        }
        screen_message (screen_size, 0, "", 1, v_quiet);
        return (0);
    }

 
 
 
    
    
    int command_ok_func = 0;
    
	if (strcmp(argv[1],"setup") == 0)
    {
        main_setup();
        command_ok_func = 1;
    }
	
	if (strcmp(argv[1],"map") == 0)
    {
        if (v_nanopore == 0) {
			main_map();
			command_ok_func = 1;
		}
		if (v_nanopore == 1) {
			main_map();
			command_ok_func = 1;
		}
		
    }

    
    if (strcmp(argv[1],"select") == 0)
    {
        main_preselect();
        command_ok_func = 1;
    }
	
	if (strcmp(argv[1],"ncopy") == 0)
    {
        main_ncopy();
        command_ok_func = 1;
    }
	    
    if (strcmp(argv[1],"genotype") == 0)
    {
        main_genotype();
        command_ok_func = 1;
    }
    
    if (strcmp(argv[1],"genotypes") == 0)
    {
        main_genotype();
        command_ok_func = 1;
    }
	
	if (strcmp(argv[1],"snp") == 0)
    {
        main_snp();
        command_ok_func = 1;
    }
	
	if (strcmp(argv[1],"snps") == 0)
    {
        main_snp();
        command_ok_func = 1;
    }
	

	if (strcmp(argv[1],"customize") == 0)
    {
        main_customize();
        command_ok_func = 1;
    }

   
    if (strcmp(argv[1],"update") == 0)
    {
        main_update();
        command_ok_func = 1;
    }
    
    if (strcmp(argv[1],"database") == 0)
    {
        main_update();
        command_ok_func = 1;
    }
    
    
    
    auto clock_end = std::chrono::steady_clock::now();
    auto diff = clock_end - clock_start;
    v_message = "Elapsed time: " + to_string(((std::chrono::duration <double, std::milli> (diff).count())/1000)) + " s";
    warnings.push_back(v_message);
    
    
    if (warnings.size() > 0)
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Warning:  " + warnings[0];
        screen_message (screen_size, 0, v_message, 1, v_quiet);
    }
    
    if (warnings.size() > 1)
    {
        for (int a = 1; a < warnings.size(); a++) {
            v_message = "          " + warnings[a];
            screen_message (screen_size, 0, v_message, 1, v_quiet);
        }
    }
    screen_message (screen_size, 0, "", 1, v_quiet);

    return 0;
}

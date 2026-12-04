//  hla-mapper
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br
// Contributions from code on tht web


#include "functions.hpp"
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <boost/range/algorithm/count.hpp>
#include <boost/algorithm/string.hpp>
#include <filesystem>

#include <iostream>
#include <cstdio>
#include <stdlib.h>
#include <stdio.h>
#include <cstdlib>
#include <fstream>
#include <vector>
#include <map>
#include <thread>
#include <pwd.h>
#include <mutex>
#include <sys/stat.h>
#include <math.h>
#include <string>
#include <thread>
#include <unordered_map>
#include <future>
#include <unistd.h>
#include <sys/resource.h>

#include <sys/ioctl.h> //for screen_size
#include <unistd.h> //for screen_size

#include "external.hpp"
#include "ThreadPool.hpp"






namespace fs = std::filesystem;

mutex mtx_debug;

using namespace std;


void screen_message (int size, int left, string message, int enter, int quiet)
{
    if(quiet == 1) {return;}
    struct winsize w;
    ioctl(STDOUT_FILENO, TIOCGWINSZ, &w);
    screen_size = w.ws_col;
	
	if ((message.length()+left) > size) {message = message.substr(0,(size-left-1));}
    cout << "\r";
    for (int a = 0; a < left; a++){cout << " ";}
    cout << message;
    for (int a = 0; a < (((size-left)-message.length())); a++){cout << " ";}
    std::cout.flush();
    if (enter == 1) {cout << endl;}
    return;
}


void help_message (int size, int left, string message, int enter, int quiet)
{
    if(quiet == 1) {return;}
    if (v_help == 0) {return;}
    struct winsize w;
    ioctl(STDOUT_FILENO, TIOCGWINSZ, &w);
    screen_size = w.ws_col;
	
	if ((message.length()+left) > size) {message = message.substr(0,(size-left-1));}
    cout << "\r";
    for (int a = 0; a < left; a++){cout << " ";}
    cout << message;
    for (int a = 0; a < (((size-left)-message.length())); a++){cout << " ";}
    std::cout.flush();
    if (enter == 1) {cout << endl;}
    return;
}


void debug_message (string message)
{
    if (v_debug == 0) {return;}
    mtx_debug.lock();
    cout << endl << "*** debug: " << message << endl;
    mtx_debug.unlock();
}

unsigned long long getTotalSystemMemory()
{
    long pages = sysconf(_SC_PHYS_PAGES);
    long page_size = sysconf(_SC_PAGE_SIZE);
    return pages * page_size;
}

string GetStdoutFromCommand(string cmd) {
    
    string data;
    FILE * stream;
    const int max_buffer = 256;
    char buffer[max_buffer];
    cmd.append(" 2>&1");
    
    stream = popen(cmd.c_str(), "r");
    if (stream) {
        while (!feof(stream))
            if (fgets(buffer, max_buffer, stream) != NULL) data.append(buffer);
        pclose(stream);
    }
    return data;
}

bool fileExists(const std::string& filename)
{
    struct stat buf;
    if (stat(filename.c_str(), &buf) != -1)
    {
        return true;
    }
    return false;
}


bool ends_with(const std::string &filename, const std::string &ext)
{
    return ext.length() <= filename.length() &&
    std::equal(ext.rbegin(), ext.rend(), filename.rbegin());
}


string findfilepath (string v_file)
{
    string v_filename = v_file.substr(0,(v_file.find_last_of("/"))+1);
    return (v_filename);
}



string mtrim (string seq, string qual)
{
    int start = -1;
    int end = -1;
    int low = 0;
    int high = 0;
    
    for (int $a = 0; $a < qual.length(); $a++) {
        double chr_phred = double(phred(qual.at($a)));
        double P = pow(double(10),(chr_phred / double(-10)));
        
        if ((P <= v_mtrim_error) && (start == -1)) {
            start = $a;
            end = $a;
            continue;
        }
        
        if ((P > v_mtrim_error) && (start >= 0)) {
            end = $a - 1;
            if ((end - start) > (high - low)) {
                low = start;
                high = end;
            }
            start = -1;
            end = -1;
            continue;
        }
    }
    
    if (start >= 0) {
        end = qual.length();
        if ((end - start) > (high - low)) {
            low = start;
            high = end;
        }
    }
    
    if (low >= high)
    {
        seq = "";
        qual = "";
    }
    
    if (low < high)
    {
        seq = seq.substr(low,(high-low+1));
        qual = string(seq.size(),'A');
    }
    
    string v_limits = "";
    if (seq.size() >= v_size) {v_limits = seq + "\n+\n" + qual;}

    return (v_limits);
}



int phred (char v_char) {
    return int(v_char) - 33;
}

double filesize(const char *filename)
{
    FILE *f = fopen(filename,"rb"); 
    
    long size = 0;
    if (fseek(f,0,SEEK_END)==0) 
        size = ftell(f);
    fclose(f);
    return size;
}


void removefile (string v_file, int v_debug)
{
    if (v_debug == 1) {return;}
    if (fileExists(v_file)) {
        const int result = remove(v_file.c_str());
    }
}

string splitcigar (string cigar)
{
    boost::replace_all(cigar, "S", "S,");
    boost::replace_all(cigar, "H", "H,");
    boost::replace_all(cigar, "M", "M,");
    boost::replace_all(cigar, "D", "D,");
    boost::replace_all(cigar, "I", "I,");
    boost::replace_all(cigar, "N", "N,");
    boost::replace_all(cigar, "P", "P,");
    boost::replace_all(cigar, "X", "X,");
    return cigar;
}

string reverse_and_complement (string seq)
{
    string rev = "";
    for (int a = seq.size(); a >= 0;a--)
    {
        string chr = seq.substr(a,1);
        if (chr == "T") {rev.append("A");continue;}
        if (chr == "A") {rev.append("T");continue;}
        if (chr == "G") {rev.append("C");continue;}
        if (chr == "C") {rev.append("G");continue;}
        if (chr == "N") {rev.append("N");continue;}
    }
    return rev;
}


std::string base_name(std::string const & path)
{
    return path.substr(path.find_last_of("/\\") + 1);
}


double median(vector<float> vec)
{
        typedef vector<int>::size_type vec_sz;

        vec_sz size = vec.size();
        if (size == 0)
                throw domain_error("median of an empty vector");

        sort(vec.begin(), vec.end());

        vec_sz mid = size/2;

        return size % 2 == 0 ? (vec[mid] + vec[mid-1]) / 2 : vec[mid];
}

string split_region (int th, string chr, int start, int end, int stutter)
{
    int rsize = end - start;
    float subsize = rsize / th;
    string result = "";
    int substart = start;
    for (int a = 1; a <= th; a++)
    {
        int subend = substart + subsize + stutter;
        if (a == th) {subend = end;}
        result.append("\n" + chr + ":" + to_string(substart-3) + "-" + to_string(subend+3));
        substart = substart + subsize;
    }
    return result.substr(1);
}


string treat_genotype (string genotype, int copyn, string gene, int pos, int depth_threshold)
{
 	vector <string> fields;
    boost::split(fields,genotype,boost::is_any_of(":"));
	
    if (fields[0].find(".") != std::string::npos) {return genotype;}
    if (fields[1].find(".") != std::string::npos) {return genotype;}
    if (fields[2].find(".") != std::string::npos) {return genotype;}


	float v_beta_adj = v_beta;
	if (v_exome == 1) {
		if (gene == "HLA-DQA1") {
			if ((pos > 32641239) && (pos < 32641640))
			{
				v_beta_adj = 0.99f;
			}
			if ((pos > 32637269) && (pos < 32637670))
			{
				v_beta_adj = 0.99f;
			}
		}
		if (gene == "HLA-DQB1") {
			if ((pos > 32660000) && (pos < 32660290))
			{
				v_beta_adj = 0.99f;
			}
		}

	}
			
    vector <string> alleles;
    if (copyn != 1) {
        boost::split(alleles,fields[0],boost::is_any_of("/"));
    }
    if (copyn == 1) {alleles.push_back(fields[0]);}
    
    float cov = 0;
    string depth = "";
	
	if (v_use_gatk == 0) {
		cov = stof(fields[1]);
		depth = fields[2];
	}
	if (v_use_gatk == 1) {
		cov = stof(fields[2]);
		depth = fields[1];
	}	
	
    vector <string> subdepth;
    boost::split(subdepth,depth,boost::is_any_of(","));
    
	if (v_nanopore == 1)
	{
		cov = 0;
		for (auto item : subdepth)
		{
			cov = cov + stof(item);
		}
	}
    
    int change = 0;
    for (int a = 0; a < alleles.size();a++)
    {
        float alleledepth = stof(subdepth[stoi(alleles[a])]);
        if (v_lowcov == 0) {
			if (alleledepth <= 2) {alleles[a] = ".";change++;}
		}
    }
    
    if (change != 0)
    {
        string newgeno = boost::algorithm::join(alleles, "/");
        return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
    }

    
    map <string,int> allelecount;
    for(auto item : alleles) {allelecount[item]++;}
    string type = "";
    if (allelecount.size() == 1) {type = "homoz";}
    if (allelecount.size() > 1) {type = "heteroz";}

    

    if (type == "homoz")
    {
        if (cov < v_alpha)
        {
            for (int a = 1; a < alleles.size();a++)
            {
                alleles[a] = ".";
            }
        }
        

        if (cov >= v_alpha)
        {
            for (int a = 0; a < alleles.size();a++)
            {
                float alleledepth = stof(subdepth[stoi(alleles[a])]);
                float ratio = alleledepth / cov;
                if (copyn == 1){
                    if (ratio <= 0.7) {alleles[a] = "."; break;}
                }

				if (copyn > 1)
				{
					if (ratio <= v_beta_adj) 
                    {
                        alleles[a] = ".";
					    break;
				    }
                }
            }
        }

        string newgeno = boost::algorithm::join(alleles, "/");
        return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
    }
	
    
    if (type == "heteroz")
    {
        // is there a major allele?
        string majorallele = "";
        string higher_depth_allele = "";
        float higher_depth_ratio = 0;
        
        for (auto item : alleles)
        {
            float alleledepth = stof(subdepth[stoi(item)]);
            float ratio = alleledepth / cov;
            if (ratio >= 0.95) {majorallele = item;}
        }

        for (auto item : alleles)
        {
            float alleledepth = stof(subdepth[stoi(item)]);
            float ratio = alleledepth / cov;
            if (higher_depth_ratio < ratio) {higher_depth_allele = item; higher_depth_ratio = ratio;}
        }
        
        if (majorallele != "")
        {
            for (int a = 0; a < alleles.size();a++)
            {
                alleles[a] = majorallele;
            }
            string newgeno = boost::algorithm::join(alleles, "/");
            return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
        }
        
        if (majorallele == "")
        {
            for (int a = 0; a < alleles.size();a++)
            {
                float alleledepth = stof(subdepth[stoi(alleles[a])]);
                float ratio = alleledepth / cov;
				
                if (ratio <= v_gamma) {
                    
                    alleles[a] = ".";
                    float min_ratio = 0.2;
                    if (v_exome == 1) {min_ratio = 0.15;}
                    
                    if ((copyn == 2) and (ratio < min_ratio))// in case an heterozygous site would have a much higher read depth than expected
                    {
                        int reads_from_major = int(higher_depth_ratio * cov);
                        int expected_in_heterogysis = reads_from_major * 2;
                        if (expected_in_heterogysis > depth_threshold)
                        {
                            alleles[a] = higher_depth_allele;
                        }
                    }
            }

            }
            string newgeno = boost::algorithm::join(alleles, "/");
            return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
        }
    }
    return genotype;
}



string treat_genotype_no_depth (string genotype, int copyn, string gene, int pos)
{
 	vector <string> fields;
    boost::split(fields,genotype,boost::is_any_of(":"));
	
    if (fields[0].find(".") != std::string::npos) {return genotype;}
    if (fields[1].find(".") != std::string::npos) {return genotype;}
    if (fields[2].find(".") != std::string::npos) {return genotype;}


	float v_beta_adj = v_beta;
	if (v_exome == 1) {
		if (gene == "HLA-DQA1") {
			if ((pos > 32641239) && (pos < 32641640))
			{
				v_beta_adj = 0.99f;
			}
			if ((pos > 32637269) && (pos < 32637670))
			{
				v_beta_adj = 0.99f;
			}
		}
		if (gene == "HLA-DQB1") {
			if ((pos > 32660000) && (pos < 32660290))
			{
				v_beta_adj = 0.99f;
			}
			if (((pos > 32664000) && (pos < 32664910)) && (v_exome == 1))
			{
				v_beta_adj = 0.99f;
			}
		}

	}
			
    vector <string> alleles;
    if (copyn != 1) {
        boost::split(alleles,fields[0],boost::is_any_of("/"));
    }
    if (copyn == 1) {alleles.push_back(fields[0]);}
    
    float cov = 0;
    string depth = "";
	
	if (v_use_gatk == 0) {
		cov = stof(fields[1]);
		depth = fields[2];
	}
	if (v_use_gatk == 1) {
		cov = stof(fields[2]);
		depth = fields[1];
	}	
	
    vector <string> subdepth;
    boost::split(subdepth,depth,boost::is_any_of(","));
    
	if (v_nanopore == 1)
	{
		cov = 0;
		for (auto item : subdepth)
		{
			cov = cov + stof(item);
		}
	}
    
    int change = 0;
    for (int a = 0; a < alleles.size();a++)
    {
        float alleledepth = stof(subdepth[stoi(alleles[a])]);
        if (v_lowcov == 0) {
			if (alleledepth <= 2) {alleles[a] = ".";change++;}
		}
    }
    
    if (change != 0)
    {
        string newgeno = boost::algorithm::join(alleles, "/");
        return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
    }

    
    map <string,int> allelecount;
    for(auto item : alleles) {allelecount[item]++;}
    string type = "";
    if (allelecount.size() == 1) {type = "homoz";}
    if (allelecount.size() > 1) {type = "heteroz";}

    

    if (type == "homoz")
    {
        if (cov < v_alpha)
        {
            for (int a = 1; a < alleles.size();a++)
            {
                alleles[a] = ".";
            }
        }
        

        if (cov >= v_alpha)
        {
            for (int a = 0; a < alleles.size();a++)
            {
                float alleledepth = stof(subdepth[stoi(alleles[a])]);
                float ratio = alleledepth / cov;
                if (copyn == 1){
                    if (ratio <= 0.7) {alleles[a] = "."; break;}
                }

				if (copyn > 1)
				{
					if (ratio <= v_beta_adj) 
                    {
                        alleles[a] = ".";
					    break;
				    }
                }
            }
        }

        string newgeno = boost::algorithm::join(alleles, "/");
        return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
    }
	
    
    if (type == "heteroz")
    {
        // is there a major allele?
        string majorallele = "";
        string higher_depth_allele = "";
        float higher_depth_ratio = 0;
        
        for (auto item : alleles)
        {
            float alleledepth = stof(subdepth[stoi(item)]);
            float ratio = alleledepth / cov;
            if (ratio >= 0.95) {majorallele = item;}
        }

        for (auto item : alleles)
        {
            float alleledepth = stof(subdepth[stoi(item)]);
            float ratio = alleledepth / cov;
            if (higher_depth_ratio < ratio) {higher_depth_allele = item; higher_depth_ratio = ratio;}
        }
        
        if (majorallele != "")
        {
            for (int a = 0; a < alleles.size();a++)
            {
                alleles[a] = majorallele;
            }
            string newgeno = boost::algorithm::join(alleles, "/");
            return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
        }
        
        if (majorallele == "")
        {
            for (int a = 0; a < alleles.size();a++)
            {
                float alleledepth = stof(subdepth[stoi(alleles[a])]);
                float ratio = alleledepth / cov;
				
                if (ratio <= v_gamma) {
                    
                    alleles[a] = ".";
                }
           }
            string newgeno = boost::algorithm::join(alleles, "/");
            return newgeno + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
        }
    }
    return genotype;
}


bool is_number(const std::string& s)
{
    std::string::const_iterator it = s.begin();
    while (it != s.end() && std::isdigit(*it)) ++it;
    return !s.empty() && it == s.end();
}



string treat_genotype_homopol (string genotype, int copyn)
{
 	if (copyn != 2) {return genotype;}
	
	vector <string> fields;
    boost::split(fields,genotype,boost::is_any_of(":"));
    if (fields[0].find(".") != std::string::npos) {return genotype;}
    if (fields[1].find(".") != std::string::npos) {return genotype;}
    if (fields[2].find(".") != std::string::npos) {return genotype;}

   
    float cov = stof(fields[1]);
	if (cov == 0) {return genotype;}
    string depth = fields[2];
	if (depth == ".") {return genotype;}
	
	vector <string> subdepth;
    boost::split(subdepth,depth,boost::is_any_of(","));
	
	
	int count = 0;
	vector <string> valid;
	for (auto item : subdepth)
	{
		if (item == ".") {count++; continue;}
		float ratio = stof(item) / cov;
		if (ratio >= 0.25) {
			valid.push_back(to_string(count));
		}
		count++;
	}
    
	if (valid.size() > 2)
	{
		string newgeno = "./.:" + fields[1] + ":" + fields[2] + ":" + fields[3];
        return newgeno;
	}

	if (valid.size() == 0)
	{
		string newgeno = "./.:" + fields[1] + ":" + fields[2] + ":" + fields[3];
        return newgeno;
	}
	
	
	if (valid.size() == 1)
	{
		
		string newgeno = valid[0] + "/" + valid[0] + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
        return newgeno;
	}
	
	if (valid.size() == 2)
	{
		
		string newgeno = valid[0] + "/" + valid[1] + ":" + fields[1] + ":" + fields[2] + ":" + fields[3];
        return newgeno;
	}
   
    return genotype;
}



string fragmentInterval(long long start_pos, long long end_pos,int max_fragment_size, int overlap_bases, string chrn) 
{
    std::ostringstream result;
    
    if (start_pos > end_pos) {
        return "Error";
    }
    
    if (max_fragment_size <= 0 || overlap_bases < 0) {
        return "Error";
    }
    
    if (overlap_bases >= max_fragment_size) {
        return "Error";
    }
    
    long long current_start = start_pos;
    long long interval_length = end_pos - start_pos + 1;
    
    if (interval_length <= max_fragment_size) {
        result << chrn << ":" << start_pos << "-" << end_pos << "\n";
        return result.str();
    }
    
    int step = max_fragment_size - overlap_bases;
    
    while (current_start <= end_pos) {
        long long current_end = std::min(current_start + max_fragment_size - 1, end_pos);
        
        result << chrn << ":" << current_start << "-" << current_end << "\n";
        
        if (current_end >= end_pos) {
            break;
        }
        current_start += step;
    }
    
    return result.str();
}


void set_max_open_files(rlim_t limit) {
    struct rlimit rl;

    if (getrlimit(RLIMIT_NOFILE, &rl) != 0)
        throw std::runtime_error("getrlimit failed: " + std::string(strerror(errno)));

    rl.rlim_cur = std::min(limit, rl.rlim_max);

    if (setrlimit(RLIMIT_NOFILE, &rl) != 0)
        throw std::runtime_error("setrlimit failed: " + std::string(strerror(errno)));
}


void ensure_bam_is_indexed(const std::string& bam_path, string message) {
    fs::path bam(bam_path);
    string filename = bam.filename();
    
    if (!fs::exists(bam)) {
        std::cerr << "hla-mapper is trying to access a BAM file that does not exist." << endl << "File: " << bam_path << endl << endl;
        return;
    }

    fs::path bai = bam_path + ".bai"; 
    
    bool need_indexing = false;

    if (!fs::exists(bai)) {
        need_indexing = true;
    } else {
        auto bam_time = fs::last_write_time(bam);
        auto bai_time = fs::last_write_time(bai);
        if (bai_time < bam_time) {
            need_indexing = true;
        }
    }

    if (need_indexing) {
        screen_message (screen_size, 0, message, 1, v_quiet);
        
        std::string command = v_samtools + " index -@ " + v_threads + " " + bam_path;
        
        int exit_code = std::system(command.c_str());
        
        if (! exit_code == 0) {std::cerr << "Error: samtools index failed with exit code " << exit_code << std::endl;}
    }

}

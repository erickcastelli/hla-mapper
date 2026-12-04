//  kir-mapper
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br

#ifndef functions_hpp
#define functions_hpp

#include <stdio.h>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/replace.hpp>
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
#include <mutex>
#include <sys/stat.h>
#include <math.h>
#include <sys/resource.h>

using namespace std;
void screen_message (int size, int left, string message, int enter, int quiet);
void help_message (int size, int left, string message, int enter, int quiet);
void debug_message (string message);
string GetStdoutFromCommand(string cmd);
unsigned long long getTotalSystemMemory();
bool fileExists(const std::string& filename);
bool ends_with(const std::string &filename, const std::string &ext);
string findfilepath (string v_file);
string mtrim (string seq, string qual);
int phred (char v_char);
double filesize(const char *filename);
void removefile (string v_file, int v_debug);
string splitcigar (string cigar);
string reverse_and_complement (string seq);
std::string base_name(std::string const & path);
double median(vector<float> vec);
string split_region (int th, string chr, int start, int end, int stutter);
string treat_genotype (string genotype, int copyn, string gene, int pos, int depth_threshold);
string treat_genotype_no_depth (string genotype, int copyn, string gene, int pos);
string treat_genotype_homopol (string genotype, int copyn);
bool is_number(const std::string& s);
string fragmentInterval(long long start_pos, long long end_pos,int max_fragment_size, int overlap_bases,string chrn);
void set_max_open_files(rlim_t limit = 50000);
void ensure_bam_is_indexed(const std::string& bam_path, string message);
#endif /* functions_hpp */

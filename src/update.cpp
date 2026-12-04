//  hla-mapper
//
//  Created by Erick C. Castelli
//  2026 GeMBio.Unesp.
//  erick.castelli@unesp.br
// Contributions from code on the web


#include <iostream>
#include <string>
#include <map>
#include <vector>
#include <set>
#include <fstream>
#include <mutex>
#include <filesystem>
#include <cctype>
#include <sstream>
#include <algorithm>
#include <unordered_set>
#include <numeric>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <climits>
#include <cstdint>
#include <iomanip>
#include <stdexcept>
#include <omp.h>
#include <sys/resource.h>
#include <stdexcept>

#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <sys/stat.h>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include "external.hpp"
#include "functions.hpp"
#include "ThreadPool.hpp"

using namespace std;
namespace fs = std::filesystem;

mutex upd;



struct Sequence {
    std::string name;
    std::string seq;
    bool is_gen = false;
    bool is_gembio = false;
};


std::string getMafftPath() {
    std::array<char, 128> buffer;
    std::string result;

    std::unique_ptr<FILE, decltype(&pclose)> pipe(popen("which mafft", "r"), pclose);
    if (!pipe) return "";

    while (fgets(buffer.data(), buffer.size(), pipe.get()) != nullptr) {
        result += buffer.data();
    }

    if (!result.empty() && result.back() == '\n') {
        result.pop_back();
    }

    return result;
}



std::vector<Sequence> parse_fasta(const std::string& path) {
    std::ifstream fh(path);
    if (!fh) throw std::runtime_error("Cannot open file: " + path);

    std::vector<Sequence> seqs;
    std::string line;
    Sequence cur;

    while (std::getline(fh, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!cur.name.empty()) seqs.push_back(std::move(cur));
            cur = {};
            cur.name = line.substr(1);
            cur.name.erase(cur.name.find_last_not_of(" \t\r\n") + 1);
            cur.is_gen = (cur.name.size() >= 4 &&
                          cur.name.substr(cur.name.size() - 4) == "_gen");
            cur.is_gembio = (cur.name.size() >= 7 &&
                          cur.name.substr(cur.name.size() - 7) == "_gembio");
        } else {
            line.erase(line.find_last_not_of(" \t\r\n") + 1);
            cur.seq += line;
        }
    }
    if (!cur.name.empty()) seqs.push_back(std::move(cur));

    return seqs;
}



inline double p_distance(const std::string& a, const std::string& b) {
    size_t comparable = 0, differ = 0;
    const size_t len = std::min(a.size(), b.size());

    for (size_t i = 0; i < len; ++i) {
        const char ca = a[i], cb = b[i];

        if (ca == '*' || ca == '|' || cb == '*' || cb == '|') continue;

        ++comparable;
        differ += (ca != cb) ? 1 : 0; 
    }

    return (comparable > 0) ? static_cast<double>(differ) / comparable : -1.0;
}



inline double p_distance_no_indel(const std::string& a, const std::string& b) {
    size_t comparable = 0, differ = 0;
    const size_t len = std::min(a.size(), b.size());

    for (size_t i = 0; i < len; ++i) {
        const char ca = a[i], cb = b[i];

        if (ca == '*' || ca == '|' || cb == '*' || cb == '|' || ca == '-' || cb == '-') continue;

        ++comparable;
        differ += (ca != cb) ? 1 : 0; 
    }

    return (comparable > 0) ? static_cast<double>(differ) / comparable : -1.0;
}



struct DistanceResult {
    std::string query; 
    std::string reference;
    double      distance;
};


std::vector<DistanceResult> compute_distances_vs_gen(
        const std::string& fasta_path,
        int n_threads = 0)
{
    auto seqs = parse_fasta(fasta_path);

    if (seqs.empty()) return {};
    const size_t aln_len = seqs[0].seq.size();
    for (auto& s : seqs)
        if (s.seq.size() != aln_len)
            throw std::runtime_error("Inconsistent alignment length in: " + s.name);

    for (auto& s : seqs)
        std::transform(s.seq.begin(), s.seq.end(), s.seq.begin(),
                       [](unsigned char c) { return std::toupper(c); });

    std::vector<size_t> gen_idx;
    for (size_t i = 0; i < seqs.size(); ++i)
        if (seqs[i].is_gen) gen_idx.push_back(i);

    if (gen_idx.empty())
        throw std::runtime_error("No _gen sequences found in the alignment");

    const size_t n_all = seqs.size();
    const size_t n_gen = gen_idx.size();
    std::vector<DistanceResult> results(n_all * n_gen);

    if (n_threads > 0) omp_set_num_threads(n_threads);

    #pragma omp parallel for schedule(dynamic, 4) default(none) \
        shared(seqs, gen_idx, results, n_all, n_gen)
    for (size_t i = 0; i < n_all; ++i) {
        for (size_t jj = 0; jj < n_gen; ++jj) {
            size_t j = gen_idx[jj];
            double d = p_distance(seqs[i].seq, seqs[j].seq);
            results[i * n_gen + jj] = { seqs[i].name, seqs[j].name, d };
        }
    }

    return results;
}



void write_distances_csv(const std::vector<DistanceResult>& results,
                         std::ostream& out,
                         int precision = 6)
{
    out << std::fixed << std::setprecision(precision);
    out << "query,reference,distance\n";
    for (auto& r : results)
        out << r.query << ',' << r.reference << ',' << r.distance << '\n';
}




std::vector<DistanceResult> compute_distances_vs_gembio(
        const std::string& fasta_path,
        int n_threads = 0)
{
    auto seqs = parse_fasta(fasta_path);

    if (seqs.empty()) return {};
    const size_t aln_len = seqs[0].seq.size();
    for (auto& s : seqs)
        if (s.seq.size() != aln_len)
            throw std::runtime_error("Inconsistent alignment length in: " + s.name);

    for (auto& s : seqs)
        std::transform(s.seq.begin(), s.seq.end(), s.seq.begin(),
                       [](unsigned char c) { return std::toupper(c); });

    std::vector<size_t> gen_idx;
    for (size_t i = 0; i < seqs.size(); ++i)
        if (seqs[i].is_gembio) gen_idx.push_back(i);

    if (gen_idx.empty())
        throw std::runtime_error("No _gembio sequences found in the alignment");

    const size_t n_all = seqs.size();
    const size_t n_gen = gen_idx.size();
    std::vector<DistanceResult> results(n_all * n_gen);

    if (n_threads > 0) omp_set_num_threads(n_threads);

    #pragma omp parallel for schedule(dynamic, 4) default(none) \
        shared(seqs, gen_idx, results, n_all, n_gen)
    for (size_t i = 0; i < n_all; ++i) {
        for (size_t jj = 0; jj < n_gen; ++jj) {
            size_t j = gen_idx[jj];
            double d = p_distance_no_indel(seqs[i].seq, seqs[j].seq);
            results[i * n_gen + jj] = { seqs[i].name, seqs[j].name, d };
        }
    }

    return results;
}












struct Interval {
    size_t start;
    size_t end;    // inclusive
};

std::vector<Interval> uppercase_intervals(const std::string& s) {
    std::vector<Interval> result;
    const size_t n = s.size();
    size_t i = 0;

    while (i < n) {
        if (!std::isupper((unsigned char)s[i])) { ++i; continue; }

        size_t start = i;
        while (i < n && std::isupper((unsigned char)s[i])) ++i;

        result.push_back({start, i - 1});
    }

    return result;
}


std::vector<size_t> gap_interior_positions(const std::string& s,
                                           size_t min_flank = 15)
{
    std::vector<size_t> result;
    const size_t n = s.size();
    size_t i = 0;

    while (i < n) {
        if (s[i] != '-') { ++i; continue; }

        // Find the extent of this run of '-'
        size_t run_start = i;
        while (i < n && s[i] == '-') ++i;
        size_t run_end = i;   // one past the last '-'
        size_t run_len = run_end - run_start;

        if (run_len <= min_flank) continue;

        for (size_t p = run_start; p < run_end; ++p) {
            size_t left  = p - run_start;          // '-' count to the left
            size_t right = run_end - 1 - p;        // '-' count to the right

            if (left >= min_flank || right >= min_flank)
                result.push_back(p);
        }
    }

    return result;
}



bool has_long_repeat(const std::string& s, size_t min_run = 6) {
    const size_t n = s.size();
    size_t i = 0;

    while (i < n) {
        size_t start = i;
        while (i < n && s[i] == s[start]) ++i;

        if (i - start > min_run) return true;
    }

    return false;
}

bool confirm(const std::string& message = "Do you want to proceed?") {
    std::cout << message << " [y/N]: ";
    std::string input;
    std::getline(std::cin, input);
    return !input.empty() && (input[0] == 'y' || input[0] == 'Y');
}


std::vector<bool> unsequenced_mask(const std::string& s, size_t min_run = 15) {
    std::vector<bool> mask(s.size(), false);
    size_t i = 0, n = s.size();

    while (i < n) {
        if (s[i] != '-') { ++i; continue; }

        size_t run_start = i;
        while (i < n && s[i] == '-') ++i;
        size_t run_end = i;

        if (run_end - run_start >= min_run) {
            for (size_t p = run_start; p < run_end; ++p)
                mask[p] = true;
        }
    }
    return mask;
}



inline double p_distance(const std::string& a,
                         const std::string& b,
                         const std::vector<bool>& mask_a,
                         const std::vector<bool>& mask_b) {
    size_t comparable = 0, differ = 0;
    const size_t len = a.size();

    for (size_t i = 0; i < len; ++i) {
        if (mask_a[i] || mask_b[i]) continue;

        ++comparable;
        differ += (a[i] != b[i]) ? 1 : 0;  // indel curto '-' conta como diferença
    }

    return (comparable > 0) ? static_cast<double>(differ) / comparable : -1.0;
}



std::vector<std::vector<double>> compute_distance_matrix(
        const std::vector<Sequence>& seqs,
        int n_threads = 0,
        size_t min_run = 15)   // tamanho mínimo para considerar não-sequenciado
{
    const size_t n = seqs.size();
    if (n == 0) return {};

    const size_t aln_len = seqs[0].seq.size();
    for (size_t i = 1; i < n; ++i)
        if (seqs[i].seq.size() != aln_len)
            throw std::runtime_error("Sequence '" + seqs[i].name +
                                     "' has inconsistent length");

    std::vector<std::string>       seqdata(n);
    std::vector<std::vector<bool>> masks(n);

    for (size_t i = 0; i < n; ++i) {
        seqdata[i] = seqs[i].seq;
        std::transform(seqdata[i].begin(), seqdata[i].end(),
                       seqdata[i].begin(), ::toupper);
        masks[i] = unsequenced_mask(seqdata[i], min_run);
    }

    std::vector<std::vector<double>> dist(n, std::vector<double>(n, 0.0));

    if (n_threads > 0) omp_set_num_threads(n_threads);

    #pragma omp parallel for schedule(dynamic, 4) default(none) \
        shared(dist, seqdata, masks, n)
    for (size_t i = 0; i < n - 1; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            double d = p_distance(seqdata[i], seqdata[j], masks[i], masks[j]);
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }

    return dist;
}



void write_csv(const std::vector<Sequence>& seqs,
               const std::vector<std::vector<double>>& dist,
               std::ostream& out,
               int precision = 8)
{
    const size_t n = seqs.size();
    out << std::fixed << std::setprecision(precision);

    for (size_t i = 0; i < n; ++i)
        out << ',' << seqs[i].name;
    out << '\n';

    for (size_t i = 0; i < n; ++i) {
        out << seqs[i].name;
        for (size_t j = 0; j < n; ++j)
            out << ',' << dist[i][j];
        out << '\n';
    }
}





void main_update() {
   
    int v_check = 0;
    if (v_output != "") {v_check = 1;}
 
    if (((v_db == "") || (v_check == 0)))
    {
        screen_message (screen_size, 0, "", 1, v_quiet);
        v_message = "Program:   " + Program_name + "::update";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "Version:   " + Program_version + ", " + Program_date;
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);

        help_message (screen_size, 0,   "Goal:      Update the hla-mapper database with recent IMGT/HLA data.", 1, v_quiet);
        help_message (screen_size, 0,   "", 1, v_quiet);
 
        
        v_message = "Usage:     hla-mapper update -alignment alignment.zip -output output_folder <options>";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        v_message = "           hla-mapper update --help";
        screen_message (screen_size, 0, v_message, 1, v_quiet);
        screen_message (screen_size, 0, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "Input options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-output     [STRING]   Output directory. Must be an empty folder.", 1, v_quiet);
        help_message (screen_size, 2,   "                       This is a temporary output folder that hla-mapper", 1, v_quiet);
        help_message (screen_size, 2,   "                       needs to process all data. You can delete it", 1, v_quiet);
        help_message (screen_size, 2,   "                       after completion.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-alignment  [STRING]   Alignment file downloaded from the IPD-IMGT/HLA database", 1, v_quiet);
        help_message (screen_size, 2,   "                       Download it from", 1, v_quiet);
        help_message (screen_size, 2,   "                       ftp://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/", 1, v_quiet);
        help_message (screen_size, 2,   "                       Example: Alignments_Rel_3631.zip", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        screen_message (screen_size, 2, "", 1, v_quiet);
        
        screen_message (screen_size, 0, "General options:", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-threads    [INTEGER]  Number of processing threads [default: " + v_threads + "]", 1, v_quiet);
        help_message (screen_size, 2,   "                       hla-mapper auto-detects available CPU cores and", 1, v_quiet);
        help_message (screen_size, 2,   "                       assigns half (maximum " + to_string(maxthreads) + " threads per run).", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "-target     [STRING]   Target genes (e.g., HLA-G,HLA-E) [default: all]", 1, v_quiet);
        help_message (screen_size, 2,   "                       Comma-separated list of specific HLA genes to analyze.", 1, v_quiet);
        help_message (screen_size, 2,   "                       Use exact gene names with no spaces between entries.", 1, v_quiet);
        help_message (screen_size, 2,   "                       If not specified, processes all detected HLA genes.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);


        screen_message (screen_size, 2, "--quiet                Suppress verbose output", 1, v_quiet);
        help_message (screen_size, 2,   "                       Disables progress messages and verbose logging.", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

        screen_message (screen_size, 2, "--help                 Detailed description of each option and flag", 1, v_quiet);
        help_message (screen_size, 2,   "", 1, v_quiet);

       screen_message (screen_size, 0, "", 1, v_quiet);

        return;
    }


    string mafft = getMafftPath();
    if (mafft == "") {
        v_message = "Please install mafft for alignments.";
        warnings.push_back (v_message);
        return;
    }
 
    if (v_output == "") {
        v_message = "Please indicate an output folder.";
        warnings.push_back (v_message);
        return;
    }

    if (! fileExists(v_alignment)) {
        v_message = "Please indicate a valid alignment ZIP file.";
        warnings.push_back (v_message);
        return;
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

 
    map <string,string> list_of_chrs;
    ifstream file_db(v_db_info.c_str());
    int db_version_ok = 0;
    for( std::string line; getline( file_db, line ); )
    {
        if (line == dbengine) {
            db_version_ok = 1;
            continue;
        }
        if (line == "") {continue;}
        vector<string> db_data;
        boost::split(db_data,line,boost::is_any_of(","));
        if (db_data[0] == "GENE")
        {
            if (db_data.size() < 3) {warnings.push_back("There is something wrong with this hla-mapper database."); db_version_ok = 0; continue;}
			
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

   			if (db_data[1] == "TAP") {v_genes.append("TAP1,TAP2,");continue;}
			if (db_data[1] == "HLA-DM") {v_genes.append("HLA-DMA,HLA-DMB,");continue;}
			if (db_data[1] == "HLA-DPAB1") {v_genes.append("HLA-DPA1,HLA-DPB1,");continue;}
			
			v_genes.append(db_data[1] + ",");

        }
    }
    file_db.close();
    

    
    if (db_version_ok == 0) {
        v_message = "There is something wrong with the database.";
        warnings.push_back (v_message);
        precheck = 0;
    }
    
    debug_message("Checking database - done");


    if (precheck == 0){ v_db = ""; main_update();return; }
	

   
  
    map <string,int> targets;
    if (v_target != "")
    {
   	
		vector <string> sub;
        boost::replace_all(v_target, " ", "");
        boost::replace_all(v_target, ",,", ",");
        boost::split(sub,v_target,boost::is_any_of(","));
        for (auto item : sub) {
			if (item == ""){continue;} 
			string v_db_genotype_test = v_db + "/genotype/known_sequences/" + item;
			boost::replace_all(v_db_genotype_test, "\\ ", " ");
			if (! fileExists(v_db_genotype_test))
			{
				    v_message = "Unknown target or target not available for genotyping: " + item;
					warnings.push_back(v_message);
					return;
			}
			targets[item] = 1;
		}
    }
    debug_message("Checking targets - done");




    v_message = "\nThis method will update the hla-mapper database, ";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "     demands up to 32Gb of RAM, and it is a slow process.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "You should use the original database provided, ";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "     which was tested and curated.";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "This is the database that will be updated: ";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "     " + v_db;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);


    if (!confirm("Continue?")) {
        std::cout << "Aborted.\n";
        return;
    }

    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "Program:   " + Program_name + "::update";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Version:   " + Program_version + ", " + Program_date;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Threads:   " + v_threads;
    screen_message (screen_size, 0, v_message, 1, v_quiet);


    debug_message("Creating output structure - start");
    // Creating output structure
	string cmd = "mkdir " + v_output;
	GetStdoutFromCommand(cmd.c_str());
    debug_message("Creating output structure - done");


	cmd = "mkdir " + v_output + "/original_alignments/";
	GetStdoutFromCommand(cmd.c_str());



// Processing alignments

    v_message = " > Processing alignments ... ";
    screen_message (screen_size, 0, v_message, 0, v_quiet);

    cmd = "unzip -o " + v_alignment + " -d " +  v_output + "/original_alignments/";
    GetStdoutFromCommand(cmd.c_str());



    vector <string> data;
    boost::split(data,v_genes,boost::is_any_of(","));


    map <string,string> alignment_gen;
    map <string,string> alignment_nuc;

    for (auto item : data)
    {
        string sub = item;
        boost::replace_all(sub, "HLA-", "");
        string alngen = v_output + "/original_alignments/alignments/" + sub + "_gen.txt";
        string alnnuc = v_output + "/original_alignments/alignments/" + sub + "_nuc.txt";

        if (sub == "E") {
            cmd = "python " + v_db + "/genotype/scripts/HLA-E.py -n " + alnnuc + " -g " + alngen;
            GetStdoutFromCommand(cmd.c_str());
            alngen.append(".edited");
            alnnuc.append(".edited");
        }

        if (sub == "DQB1") {
            cmd = "python " + v_db + "/genotype/scripts/HLA-DQB1.py -n " + alnnuc + " -g " + alngen;
            GetStdoutFromCommand(cmd.c_str());
            alnnuc.append(".edited");
        }

        if (sub == "DRB4") {
            cmd = "python " + v_db + "/genotype/scripts/HLA-DRB4.py " + alnnuc;
            GetStdoutFromCommand(cmd.c_str());
            alnnuc.append(".edited");
        }

        if (fileExists(alngen)) {alignment_gen[item] = alngen;}
        if (fileExists(alnnuc)) {alignment_nuc[item] = alnnuc;}
    }



    map <string,string> gene_structure_gen;
    map <string,string> gene_structure_nuc;

    gene_structure_gen["HLA-A"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,Intron-7,Exon-8,3'UTR";
    gene_structure_nuc["HLA-A"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7,Exon-8";

    gene_structure_gen["HLA-B"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,3'UTR";
    gene_structure_nuc["HLA-B"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7";

    gene_structure_gen["HLA-C"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,Intron-7,Exon-8,3'UTR";
    gene_structure_nuc["HLA-C"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7,Exon-8";

    gene_structure_gen["HLA-E"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,Intron-7,Exon-8,3'UTR";
    gene_structure_nuc["HLA-E"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7,Exon-8";

    gene_structure_gen["HLA-F"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,Intron-7,Exon-8,3'UTR";
    gene_structure_nuc["HLA-F"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7,Exon-8";

    gene_structure_gen["HLA-G"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-G"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-H"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,Intron-7,Exon-8,3'UTR";
    gene_structure_nuc["HLA-H"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7,Exon-8";

    gene_structure_gen["MICA"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["MICA"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["MICB"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["MICB"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DRA"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,3'UTR";
    gene_structure_nuc["HLA-DRA"] = "Exon-1,Exon-2,Exon-3,Exon-4";

    gene_structure_gen["HLA-DOA"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,3'UTR";
    gene_structure_nuc["HLA-DOA"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5";

    gene_structure_gen["HLA-DOB"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DOB"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DMA"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,3'UTR";
    gene_structure_nuc["HLA-DMA"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5";

    gene_structure_gen["HLA-DMB"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DMB"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DRB1"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DRB1"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DRB3"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DRB3"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DRB4"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DRB4"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DRB5"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DRB5"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DQA1"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,3'UTR";
    gene_structure_nuc["HLA-DQA1"] = "Exon-1,Exon-2,Exon-3,Exon-4";

    gene_structure_gen["HLA-DQB1"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DQB1"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DQA2"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,3'UTR";
    gene_structure_nuc["HLA-DQA2"] = "Exon-1,Exon-2,Exon-3,Exon-4";

    gene_structure_gen["HLA-DQB2"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,3'UTR";
    gene_structure_nuc["HLA-DQB2"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6";

    gene_structure_gen["HLA-DPA1"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,3'UTR";
    gene_structure_nuc["HLA-DPA1"] = "Exon-1,Exon-2,Exon-3,Exon-4";

    gene_structure_gen["HLA-DPB1"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,3'UTR";
    gene_structure_nuc["HLA-DPB1"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5";

    gene_structure_gen["HLA-DPB2"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,3'UTR";
    gene_structure_nuc["HLA-DPB2"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5";

    gene_structure_gen["TAP1"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,Intron-7,Exon-8,Intron-8,Exon-9,Intron-9,Exon-10,Intron-10,Exon-11,3'UTR";
    gene_structure_nuc["TAP1"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7,Exon-8,Exon-9,Exon-10,Exon-11";
    
    gene_structure_gen["TAP2"] = "5'UTR,Exon-1,Intron-1,Exon-2,Intron-2,Exon-3,Intron-3,Exon-4,Intron-4,Exon-5,Intron-5,Exon-6,Intron-6,Exon-7,Intron-7,Exon-8,Intron-8,Exon-9,Intron-9,Exon-10,Intron-10,Exon-11,3'UTR";
    gene_structure_nuc["TAP2"] = "Exon-1,Exon-2,Exon-3,Exon-4,Exon-5,Exon-6,Exon-7,Exon-8,Exon-9,Exon-10,Exon-11";


    for (auto mainloop : alignment_gen)
    {
        string gene = mainloop.first;
        string genfile = mainloop.second;
        string nucfile = alignment_nuc[gene];

        if (gene_structure_gen.find(gene) == gene_structure_gen.end()) {continue;}

        string refgembio = v_db + "/genotype/references/" + gene + ".fas";
        if (! fileExists(refgembio)) {continue;}


        map <string,int> ignored_alleles;

        if (targets.size() != 0) {
            if (targets.find(gene) == targets.end())
            {
                continue;
            }
        }

        v_message = " > Processing " + gene + " ... loading alignments ...";
        screen_message (screen_size, 0, v_message, 0, v_quiet);


        string cmd = "mkdir " + v_output + "/" + gene;
	    GetStdoutFromCommand(cmd.c_str());
        cmd = "mkdir " + v_output + "/" + gene + "/fasta";
	    GetStdoutFromCommand(cmd.c_str());
        cmd = "mkdir " + v_output + "/" + gene + "/fastq";
	    GetStdoutFromCommand(cmd.c_str());

        unordered_map <string,string> raw_gen;
        map <string,int> gen_alleles;
        string ref = "";

        debug_message("Loading gen - start");
        ifstream gen(genfile.c_str());
        for( std::string line; getline( gen, line ); )
        {
            if (line == "") {continue;}
            if (line.substr(0,1) == "#"){continue;}
            if (line.substr(0,5) == " gDNA"){continue;}
            if (line.substr(0,4) == "Plea"){continue;}
            if (line.substr(0,4) == "    "){continue;}


            vector<std::string> tokens;
            boost::split(tokens, line, boost::is_space(), boost::token_compress_on);
            
            if (ref == "") {ref = tokens[1];}
            string allele = tokens[1];
            if (ignored_alleles.find(allele) != ignored_alleles.end()) {continue;}
            gen_alleles[allele] = 1;

            for (int a = 2; a < tokens.size(); a++) {raw_gen[allele].append(tokens[a]);}
        }
        gen.close();

        for (auto item : gen_alleles)
        {
            string allele = item.first;
            string seq = raw_gen[allele];
            string refseq = raw_gen[ref];
            if (allele == ref) {continue;}
            for (int a = 0; a < seq.size();a++)
            {
                if (seq.substr(a,1) == "-")
                {
                    string chr = refseq.substr(a,1);
                    seq.at(a) = chr[0];
                }
            }
            raw_gen[allele] = seq;
        }
        debug_message("Loading gen - end");


        debug_message("Loading nuc - start");
        unordered_map <string,string> raw_nuc;
        map <string,int> nuc_alleles;
        string ref_nuc = "";

	int group_start = 0;
	int force_end = 0;
	

        ifstream nuc(nucfile.c_str());
        for( std::string line; getline( nuc, line ); )
        {
            if (line == "") {group_start = 0; continue;}
            if (line.substr(0,1) == "#"){continue;}
            if (line.substr(0,5) == " cDNA"){continue;}
            if (line.substr(0,5) == " AA c"){group_start = 1; continue;}
            if (line.substr(0,4) == "Plea"){continue;}
            if (line.substr(0,4) == "    "){continue;}

            vector<std::string> tokens;
            boost::split(tokens, line, boost::is_space(), boost::token_compress_on);
            
            if (ref_nuc == "") {ref_nuc = tokens[1];}
            string allele = tokens[1];

	    if (group_start == 1) {
	    	if (tokens[1] != ref_nuc) {force_end = 1;}
	    	group_start = 0;
	    }
	    
	    if (force_end == 1)
	    {
	    	continue;
	    }
	    

            if (ignored_alleles.find(allele) != ignored_alleles.end()) {continue;}
            nuc_alleles[allele] = 1;

            for (int a = 2; a < tokens.size(); a++) {raw_nuc[allele].append(tokens[a]);}
        }
        nuc.close();

        for (auto item : nuc_alleles)
        {
            string allele = item.first;
            string seq = raw_nuc[allele];
            string refseq = raw_nuc[ref_nuc];
            if (allele == ref_nuc) {continue;}
            for (int a = 0; a < seq.size();a++)
            {
                if (seq.substr(a,1) == "-")
                {
                    string chr = refseq.substr(a,1);
                    seq.at(a) = chr[0];
                }
            }
            raw_nuc[allele] = seq;

        }
        debug_message("Loading nuc - end");


        debug_message("trecking segments - start");

        map <pair<string,string>,string> gen_segments;
        map <pair<string,string>,string> nuc_segments;

        vector <string> features_gen;
        boost::split(features_gen,gene_structure_gen[gene],boost::is_any_of(","));

        for (auto item : gen_alleles)
        {
            string allele = item.first;
            debug_message("processing " + allele);

            string seq = raw_gen[allele];
            vector <string> data;
            boost::split(data,seq,boost::is_any_of("|"));
            for (int a = 0 ; a < data.size(); a++)
            {
                string type = features_gen[a];
                pair <string,string> k = make_pair(allele,type);
                gen_segments[k] = data[a];
            }
        }       
        debug_message("trecking segments - gen has ended ");
 
        vector <string> features_nuc;
        boost::split(features_nuc,gene_structure_nuc[gene],boost::is_any_of(","));

        for (auto item : nuc_alleles)
        {
            string allele = item.first;
            string seq = raw_nuc[allele];
            vector <string> data;
            boost::split(data,seq,boost::is_any_of("|"));
            for (int a = 0 ; a < data.size(); a++)
            {
                string type = features_nuc[a];
                pair <string,string> k = make_pair(allele,type);
                nuc_segments[k] = data[a];
            }
        }              

        debug_message("trecking segments - nuc has ended ");


        

        map <string,string> alignment;
        
        for (auto item : gen_alleles)
        {
            string allele = item.first;
            string seq = "";
 
            for (auto feature: features_gen)
            {
                pair <string,string> k = make_pair(allele,feature);
                string sub = gen_segments[k];

                if (feature.substr(0,4) == "Exon") {
                    sub= nuc_segments[k];
                }

                seq.append("|" + sub);
            }
            alignment[allele] = seq;
        }

        for (auto item : nuc_alleles)
        {
            string allele = item.first;
            if (gen_alleles.find(allele) != gen_alleles.end()) {continue;}
            string seq = "";

            for (auto feature: features_gen)
            {
                pair <string,string> k = make_pair(allele,feature);
 
                if (nuc_segments.find(k) == nuc_segments.end())
                {
                    pair <string,string> j = make_pair(ref,feature);
                    string refsub = gen_segments[j];
                    string miss(refsub.size(),'*');
                    seq.append("|" + miss); 
                    continue;
                }
                
                string sub = nuc_segments[k];

                seq.append("|" + sub);
            }
            alignment[allele] = seq;
        }

        string outalnfile = v_output + "/" + gene + "/fasta/combined_with_marks.fas";
        ofstream outaln;
		outaln.open (outalnfile.c_str());
        int size = alignment[ref].size();
        for (auto item : alignment)
        {
           string allele = item.first;
           string name = allele;
           
            
           if (gene == "HLA-DRB3") {if (allele == "DRB1*01:01:01:01") {continue;}}
           if (gene == "HLA-DRB4") {if (allele == "DRB1*01:01:01:01") {continue;}}
           if (gene == "HLA-DRB5") {if (allele == "DRB1*01:01:01:01") {continue;}}
            
            
            if (gen_alleles.find(allele) != gen_alleles.end()) {name.append("_gen");}
            else {name.append("_nuc");}
            string seq = item.second;

            if (seq.size() != size) {
                ignored_alleles[allele] = 1;
                continue;
            }

            outaln << ">" << name << endl;
            outaln << seq << endl;
        }
        outaln.close();


    

        v_message = " > Processing " + gene + " ... calculating distances ...";
        screen_message (screen_size, 0, v_message, 0, v_quiet);


        debug_message ("Computing distances");
        auto results = compute_distances_vs_gen(outalnfile, stoi(v_threads));
        string outdistfile = v_output + "/" + gene + "/distances.txt";
        ofstream dist;
		dist.open (outdistfile.c_str());
        write_distances_csv(results, dist);
        dist.close();


        map <string,string> closest_allele;
        map <string,float> closest_distance;

        debug_message ("Getting closest allele");
        for (const auto& [seq_name, ref_name, dist] : results) 
        {
            string alleleA = seq_name;
            string alleleB = ref_name;
            float distvalue = dist;

            boost::replace_all(alleleA, "_gen", "");
            boost::replace_all(alleleB, "_gen", "");
            boost::replace_all(alleleA, "_nuc", "");
            boost::replace_all(alleleB, "_nuc", "");

            if (alleleA == alleleB) {continue;}

            if (closest_allele.find(alleleA) == closest_allele.end()) {closest_allele[alleleA] = alleleB; closest_distance[alleleA] = dist; continue;}
            if (dist < closest_distance[alleleA]) {closest_allele[alleleA] = alleleB; closest_distance[alleleA] = dist; continue;}            
        }


        outdistfile = v_output + "/" + gene + "/closest_alleles.txt";
        ofstream outclosest;
        outclosest.open (outdistfile.c_str());
        for (auto item : closest_allele)
        {
            outclosest << item.first << "\t" << item.second << endl;
        }
        outclosest.close(); 






        v_message = " > Processing " + gene + " ... predicting unsequenced segments ...";
        screen_message (screen_size, 0, v_message, 0, v_quiet);

        map <string,string> alignments_predictions;
        alignments_predictions[ref] = alignment[ref];
        for (auto item : alignment)
        {
            string allele = item.first;
            if (gene == "HLA-DRB3") {if (allele == "DRB1*01:01:01:01") {continue;}}
            if (gene == "HLA-DRB4") {if (allele == "DRB1*01:01:01:01") {continue;}}
            if (gene == "HLA-DRB5") {if (allele == "DRB1*01:01:01:01") {continue;}}
            
            if (ignored_alleles.find(allele) != ignored_alleles.end()) {continue;}
            if (allele == ref) {continue;}

            string closest = closest_allele[allele];
            string refseq = alignment[closest];
            string seq = item.second;

            for (int a = 0; a < seq.size(); a++)
            {
                if (seq.substr(a,1) == "*"){
                    string chr = refseq.substr(a,1);
                    transform(chr.begin(), chr.end(), chr.begin(), [](unsigned char c){ return std::tolower(c); });
                    seq.at(a) = chr[0];
                }
            }
            alignments_predictions[allele] = seq;
        }


        string outexonsurrounds = v_output + "/" + gene + "/fasta/combined_with_marks_predicted.fas";
        ofstream outpredicted;
		outpredicted.open (outexonsurrounds.c_str());

        string outalncleanfile = v_output + "/" + gene + "/fasta/combined_with_predicted.fas";
        ofstream outalnclean;
		outalnclean.open (outalncleanfile.c_str());


        for (auto item : alignments_predictions)
        {
            string seq = item.second;
            
            outpredicted << ">" << item.first << endl;
            outpredicted << item.second << endl;

            string cleanseq = item.second;
            boost::replace_all(cleanseq, "|", "");
            outalnclean << ">" << item.first << endl;
            outalnclean  << cleanseq << endl;

        }
        outpredicted.close();

     
 
        v_message = " > Processing " + gene + " ... searching for surrounding sequences ...";
        screen_message (screen_size, 0, v_message, 0, v_quiet);
        string fasta_with_gembio_tmp = v_output + "/" + gene + "/fasta/combined_with_predicted_gembio.tmp.fas";
        string fasta_with_gembio = v_output + "/" + gene + "/fasta/combined_with_predicted_gembio.fas";


        debug_message("Starting mafft");
        cmd = mafft + " --6merpair --anysymbol --adjustdirection --maxiterate 0 --thread 5 --add " + refgembio + " " + outalncleanfile  + " > " + fasta_with_gembio;
        GetStdoutFromCommand(cmd.c_str());


        debug_message("Calculating distances");

        auto results_gembio = compute_distances_vs_gembio(fasta_with_gembio, stoi(v_threads));

        string outdistgembiofile = v_output + "/" + gene + "/distances.gembio.txt";
        ofstream distgembio;
		  distgembio.open (outdistgembiofile.c_str());
        write_distances_csv(results_gembio, distgembio);
        distgembio.close();


        map <string,string> closest_allele_gembio;
        map <string,float> closest_distance_gembio;

        for (const auto& [seq_name, ref_name, dist] : results_gembio) 
        {
            string alleleA = seq_name;
            string alleleB = ref_name;
            float distvalue = dist;

            if (alleleA.find("gembio") != std::string::npos) {continue;}
            if (alleleA == alleleB) {continue;}

            if (closest_allele_gembio.find(alleleA) == closest_allele_gembio.end()) {closest_allele_gembio[alleleA] = alleleB; closest_distance_gembio[alleleA] = dist; continue;}
            if (dist < closest_distance_gembio[alleleA]) {closest_allele_gembio[alleleA] = alleleB; closest_distance_gembio[alleleA] = dist; continue;}            
        }



        string outdistfilegembio = v_output + "/" + gene + "/closest_alleles_gembio.txt";
        ofstream outclosestgembio;
        outclosestgembio.open (outdistfilegembio.c_str());
        for (auto item : closest_allele_gembio)
        {
            outclosestgembio << item.first << "\t" << item.second << endl;
        }
        outclosestgembio.close(); 

        

        map <string,string> source_sequences;
        string id = "";
        ifstream fasgembio(fasta_with_gembio.c_str());
        for( std::string line; getline( fasgembio, line ); )
        {
            if (line == "") {continue;}
            if (line.substr(0,1) == ">") {id = line.substr(1); continue;}
            source_sequences[id].append(line);
        }
        fasgembio.close();
        
        map <string,string> upper_sequences;
        map <string,string> lower_sequences;



        for (auto item : source_sequences)
        {
            if (item.first.find("gembio") != std::string::npos) {continue;}
            string closest = closest_allele_gembio[item.first];
            string closest_seq = source_sequences[closest];
            string seq = item.second;


            int start = 0;
            for (int a = 0; a < seq.size(); a++)
            {
                if (seq.substr(a,1) != "." && seq.substr(a,1) != "*" && seq.substr(a,1) != "-") {start = a; break;}
            }
            if (start > 0)
            {
                string upper = closest_seq.substr(0,start);
                transform(upper.begin(), upper.end(), upper.begin(), [](unsigned char c){ return std::tolower(c); });
                upper_sequences[item.first] = upper;
            }
           
            int end = 0;
            for (int a = (seq.size()-1); a >= 0; )
            {
                if (seq.substr(a,1) != "." && seq.substr(a,1) != "*" && seq.substr(a,1) != "-") {end = a; break;}
                a = a - 1;
            }
            if (seq.size() >= (end + 10))
            {
                string lower = closest_seq.substr(end+1);
                transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c){ return std::tolower(c); });
                lower_sequences[item.first] = lower;
            }

        }





        v_message = " > Processing " + gene + " ... writting fasta and fastq ...";
        screen_message (screen_size, 0, v_message, 0, v_quiet);


        ofstream outplotfull;
        string outplotfullfile = v_output + "/" + gene + "/" + gene + ".full.plot.structure.txt";
        outplotfull.open (outplotfullfile.c_str());
 
        ofstream outplotfullfasta;
        string outplotfullfastafile = v_output + "/" + gene + "/" + gene + ".full.plot.fas";
        outplotfullfasta.open (outplotfullfastafile.c_str());
        
        ofstream outplotcdsfasta;
        string outplotcdsfastafile = v_output + "/" + gene + "/" + gene + ".cds.plot.fas";
        outplotcdsfasta.open (outplotcdsfastafile.c_str());

        map <string,string> motifs_cds;
        map <string,string> motifs_full;
        unordered_map <string,int> motifs;


        for (auto item : alignments_predictions)
        {
            string seq = item.second;
            string allele = item.first;

 
            int start = 1;
            

            seq.replace(0,1,"|" + upper_sequences[allele]);
            seq.append(lower_sequences[allele]);

            boost::replace_all(seq, "-", "");
            boost::replace_all(seq, ".", "");
            boost::replace_all(seq, "*", "");

            vector <string> data;
            boost::split(data,seq.substr(1),boost::is_any_of("|"));
            string allele_structure = "";
            string cds_sequence = "";
            for (int a = 0; a < data.size(); a++)
            {
                string type = features_gen[a];
                string sub = data[a];

                int end = start + sub.size() - 1;
                allele_structure.append(allele + "\t" + type + "\t" + to_string(start) + "\t" + to_string(end) + "\n") ;
                start = end + 1;

                if (type.substr(0,3) != "Exo") {
                    string tolower = sub;
                    transform(tolower.begin(), tolower.end(), tolower.begin(), [](unsigned char c){ return std::tolower(c); });
                    cds_sequence.append(tolower);
                }
                else {cds_sequence.append(sub);}



                for (auto& iv : uppercase_intervals(data[a]))
                {
                    int start = iv.start;
                    int end = iv.end;

                    string sub = data[a].substr(start,(end-start));
                    if (sub.size() < 25) {continue;}
                    for (int b = 0; b < (sub.size() - 25); b++)
                    {
                        string motif = sub.substr(b,25);
                        motifs_full[allele].append("," + motif);
                        if (type.substr(0,3) == "Exo") {motifs_cds[allele].append("," + motif);}
                        motifs[motif]++;
                        b = b + 5;
                    }

                }

            }

            boost::replace_all(seq, "|", "");

            outplotfull << allele_structure;
            outplotfullfasta << ">ref_" + allele + "\n";
            outplotfullfasta << seq + "\n";
            outplotcdsfasta << ">ref_" + allele + "\n";
            outplotcdsfasta << cds_sequence + "\n";

        }
        outplotfull.close();
        outplotfullfasta.close();
        outplotcdsfasta.close();


        map <string,string> fastq_files;
        
        for (auto item : alignments_predictions)
        {
            string allele = item.first;
            
            string suballele = allele;
            boost::replace_all(suballele, ":", "_");
            boost::replace_all(suballele, "*", "_");

            string seq = item.second;

            seq = upper_sequences[allele] + seq + lower_sequences[allele];
            boost::replace_all(seq, "-", "");
            boost::replace_all(seq, ".", "");
            boost::replace_all(seq, "*", "");
            boost::replace_all(seq, "|", "");

            int surround = 10;
            ofstream outfastq;
            string fastqfile = v_output + "/" + gene + "/fastq/" + suballele + ".fastq";
            fastq_files[allele] = fastqfile;
            outfastq.open (fastqfile.c_str());
            int readnumber = 0;
            for (auto& iv : uppercase_intervals(seq))
            {
                int start = iv.start;
                int end = iv.end;

                int size = end - start;
                int subsurround = surround;
                if (size <= 30) {subsurround = 20;}

                if (start >= subsurround) {start = start - subsurround;}
                end = end + subsurround;

                string sub = seq.substr(start,(end - start));
                string qual (sub.size(),'A');

                for (int a = 1; a <= 20; a++)
                {
                    readnumber = readnumber + a;
                    outfastq << "@ref_" << allele << "_" << readnumber << endl;
                    outfastq << sub << endl;
                    outfastq << "+" << endl;
                    outfastq << qual << endl;
                }

            }
            outfastq.close();
        }


 
        v_message = " > Processing " + gene + " ... mapping reads ...";
        screen_message (screen_size, 0, v_message, 0, v_quiet);       

        ThreadPool minimap_aln(stoi(v_threads)) ;
		std::vector< std::future<int> > results_minimap;

        string sqline = "";
        for (auto item : list_of_chrs)
        {
            sqline.append("@SQ\tSN:" + item.first + "\tLN:" + item.second + "\n");
        }

        vector <string> bam_list;
        for (auto item: fastq_files)
        {
            string file = item.second;
            string allele = item.first;
            results_minimap.emplace_back(
				minimap_aln.enqueue([file,gene,allele,sqline,&bam_list,gen_alleles]
					{
                        string outtmp = file + ".tmp.sam";
                        string outlog = file + ".tmp.log";
                        string subgene = gene;

                        if ((subgene == "HLA-DMA") || (subgene == "HLA-DMB")) {subgene = "HLA-DM";}
                        if ((subgene == "HLA-DPA1") || (subgene == "HLA-DPB1")) {subgene = "HLA-DPAB1";}
                        if ((subgene == "TAP1") || (subgene == "TAP2")) {subgene = "TAP";}

                        string maptype = "map-ont";
                        if (gen_alleles.find(allele) == gen_alleles.end()) {maptype = "sr";}


                        string cmd = v_minimap + " -x " + maptype + " -A 1 -B 2 -O 2,12 -a " + " -R '@RG\\tID:ref_" + allele + "\\tLB:ref_" + allele + "\\tSM:ref_" + allele + "\\tPL:illumina\\tPU:ref_" + allele + "' -o " + outtmp + " " + v_db + "/reference/dna/" + subgene + ".fasta " + file + " > " + outlog;
                        if (gene == "HLA-DRB1")
                        {
                            cmd = v_minimap + " -x " + maptype + " -B 1 -k 11 -w 2 -a " + " -R '@RG\\tID:ref_" + allele + "\\tLB:ref_" + allele + "\\tSM:ref_" + allele + "\\tPL:illumina\\tPU:ref_" + allele + "' -o " + outtmp + " " + v_db + "/reference/dna/" + subgene + ".fasta " + file + " > " + outlog;
                        }
                        if (gene == "HLA-DRB5")
                        {
                            cmd = v_minimap + " -x " + maptype + " -B 2 -O 2,12 -a " + " -R '@RG\\tID:ref_" + allele + "\\tLB:ref_" + allele + "\\tSM:ref_" + allele + "\\tPL:illumina\\tPU:ref_" + allele + "' -o " + outtmp + " " + v_db + "/reference/dna/" + subgene + ".fasta " + file + " > " + outlog;
                        }


                        GetStdoutFromCommand(cmd.c_str());
                        string out = file + ".sam";

                        ifstream sam(outtmp.c_str());
                        ofstream samconverted;
		                samconverted.open (out.c_str());
                        for( std::string line; getline( sam, line ); )
                        {
                            
                            if (line.substr(0,3) == "@SQ")
                            {
                                samconverted << sqline;
                                continue;
                            }
                            
                            if (line.substr(0,3) == "ref")
                            {   
                                vector <string> data;
                                boost::split(data,line,boost::is_any_of("\t"));
                                if (data[3] == "*") {continue;}
                                else {
                                    int correct = stoi(data[3]) + (gene_opt_start[subgene] - 500) - 1;
                                    data[3] = to_string(correct);
                                    data[2] = chr_hg38[subgene];
                                    if (data[1] != "4") {data[4] = "60";} 
                                    string newline = data[0];
			                        for (int a = 1; a < data.size(); a++) {newline.append("\t" + data[a]);}
                                    samconverted << newline << endl;
                                    continue;
                                }

                            }
                            else{
                                samconverted << line << endl;
                                continue;
                            }
                        }
                        sam.close();
                        samconverted.close();

 
                        cmd = v_samtools + " sort " + out + " > " + out + ".bam";
                        GetStdoutFromCommand(cmd.c_str());
                        cmd = v_samtools + " index " + out + ".bam";
                        GetStdoutFromCommand(cmd.c_str());
                        upd.lock();
                        bam_list.push_back(out + ".bam");
                        upd.unlock();
                        return 1;
					})
			);
        }
		for(auto && result: results_minimap){result.get();} // waiting for all threads


        set_max_open_files(50000);

        v_message = " > Processing " + gene  + " ... merging BAM files ...";       
        screen_message (screen_size, 0, v_message, 0, v_quiet);

        cmd = "ulimit -n 50000";
        GetStdoutFromCommand(cmd.c_str());

        ofstream list;
        string outlist = v_output + "/" + gene + "/" + gene + ".bam_list.txt";
        list.open (outlist.c_str());
        for (auto item : bam_list) {list << item << endl;}
        list.close();


        string bamout = v_output + "/" + gene + "/" + gene + ".bam";
        cmd = v_samtools + " merge -@ " + v_threads + " -f -o " + bamout + " -b " + outlist;
        GetStdoutFromCommand(cmd.c_str());

        cmd = v_samtools + " index -@ " + v_threads + " " + bamout;
        GetStdoutFromCommand(cmd.c_str());






        v_message = " > Processing " + gene  + " ... checking motifs ...";       
        screen_message (screen_size, 0, v_message, 0, v_quiet);

        string mandatory_motifs_file = v_db + "/genotype/mandatory_motifs.txt";
        ifstream mandatory_motifs(mandatory_motifs_file.c_str());
        for( std::string line; getline( mandatory_motifs, line ); )
        {
            if (line == "") {continue;}
            vector <string> data;
            boost::split(data,line,boost::is_any_of("\t"));
            if (motifs_cds.find(data[0]) == motifs_cds.end()) {continue;} 
            motifs_cds[data[0]].append("," + data[1]);
        }
        mandatory_motifs.close();


        vector <string> cds_motifs;
        for (auto item : motifs_cds)
        {
            string allele = item.first;
            string list = "";
 
            string motif_list = item.second;
            vector <string> data;
            boost::split(data,motif_list,boost::is_any_of(","));
            map <int,string> best_motifs;
            for (auto motif : data)
            {
                if (motif == "") {continue;}
                if (has_long_repeat(motif, 7)) {continue;}
                int count = motifs[motif];
                best_motifs[count].append("," + motif);
            }

            int valid = 0;
            for (auto loop : best_motifs)
            {
                int count = loop.first;
                string motifs = loop.second;
                vector <string> data;
                boost::split(data,motifs,boost::is_any_of(","));
                for (auto motif : data)
                {
                    if (motif == "") {continue;}
                    list.append("," + motif);
                    valid++;
                    if (valid == 20) {break;}
                }
                if (valid == 20) {break;}
            }
            cds_motifs.push_back("ref_" + allele + "\t" + list.substr(1));
        }

        vector <string> full_motifs;
        for (auto item : motifs_full)
        {
            string allele = item.first;
            string list = "";
 
            string motif_list = item.second;
            vector <string> data;
            boost::split(data,motif_list,boost::is_any_of(","));
            map <int,string> best_motifs;
            for (auto motif : data)
            {
                if (motif == "") {continue;}
                if (has_long_repeat(motif, 7)) {continue;}
                int count = motifs[motif];
                best_motifs[count].append("," + motif);
            }

            int valid = 0;
            for (auto loop : best_motifs)
            {
                int count = loop.first;
                string motifs = loop.second;
                vector <string> data;
                boost::split(data,motifs,boost::is_any_of(","));
                for (auto motif : data)
                {
                    if (motif == "") {continue;}
                    list.append("," + motif);
                    valid++;
                    if (valid == 20) {break;}
                }
                if (valid == 20) {break;}
            }
            full_motifs.push_back("ref_" + allele + "\t" + list.substr(1));
        }


        ofstream outmotifcds;
        string outmotifcdsfile = v_output + "/" + gene + "/" + gene + ".motifs_cds.txt";
		outmotifcds.open (outmotifcdsfile.c_str());
        for (auto item : cds_motifs) { outmotifcds << item << endl;}
        outmotifcds.close();
        
        ofstream outmotiffull;
        string outmotiffullfile = v_output + "/" + gene + "/" + gene + ".motifs_full.txt";
		outmotiffull.open (outmotiffullfile.c_str());
        for (auto item : full_motifs) { outmotiffull << item << endl;}
        outmotiffull.close();     


        ofstream outskipped;
        string outskippedfile = v_output + "/" + gene + "/" + gene + ".skipped_alleles.txt";
		outskipped.open (outskippedfile.c_str());
        for (auto item : ignored_alleles) { outskipped << item.first << endl;}
        outskipped.close();     



        string newres_cds_motif = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".motifs_cds.txt";
        fs::copy_file(outmotifcdsfile , newres_cds_motif , fs::copy_options::overwrite_existing);

        string newres_full_motif = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".motifs_full.txt";
        fs::copy_file(outmotiffullfile , newres_full_motif , fs::copy_options::overwrite_existing);

        string newres_plot_structure = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".full.plot.structure.txt";
        fs::copy_file(outplotfullfile , newres_plot_structure , fs::copy_options::overwrite_existing);

        string newres_plot_full_fas = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".full.plot.fas";
        fs::copy_file(outplotfullfastafile  , newres_plot_full_fas , fs::copy_options::overwrite_existing);

        string newres_plot_cds_fas = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".cds.plot.fas";
        fs::copy_file(outplotcdsfastafile  , newres_plot_cds_fas, fs::copy_options::overwrite_existing);
 
        string newres_bam = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".bam";
        fs::copy_file(bamout , newres_bam, fs::copy_options::overwrite_existing);
 
        newres_bam = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".bam.bai";
        fs::copy_file(bamout + ".bai" , newres_bam, fs::copy_options::overwrite_existing);
 
        string skipped = v_db + "/genotype/known_sequences/" + gene + "/" + gene + ".skipped_alleles.txt";
        fs::copy_file(outskippedfile , skipped, fs::copy_options::overwrite_existing);


        v_message = " > Processing " + gene  + " ... done";       
        screen_message (screen_size, 0, v_message, 1, v_quiet);

    }

    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "You can delete the temporary output folder:";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "  " + v_output;
    screen_message (screen_size, 0, v_message, 1, v_quiet);

}  // end function 
    	



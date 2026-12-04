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

#include "setup.hpp"
#include "external.hpp"
#include "functions.hpp"


string tested_versions (map <string,int> versions, string binname)
{
    if (binname == "") {return "";}
    if (versions.size() == 0) {return "";}

    string res = binname + ", version(s) ";
    for (auto item : versions)
    {
        res.append (" " + item.first);
    }

    return res;
}


string get_binpath_with_version (map <string,int> versions, string binname, string binsearch, string version_search)
{
    
    screen_message (screen_size, 0, "", 1, v_quiet);
    string program = binname;
    if (program == "") {return "";}
    string binpath = "";
    string command = "which " + binsearch;
    cout << "\033[1m**** Configuring " << program << " ***\033[0m" << endl;
    string item = GetStdoutFromCommand(command);
    item.erase(std::remove(item.begin(), item.end(), '\n'), item.end());
    
test_start:
    if (item != "")
    {
        cout << program << " (automatic detection): " << item << endl;
        cout << "Use this one (y), or change it (c), or quit (q): ";
        string res = "";
        cin >> res;
        res.erase(std::remove(res.begin(), res.end(), '\n'), res.end());
        int valid = 0;
        if ((res == "y") || (res == "Y")) {valid = 1; binpath = item;}
        if ((res == "c") || (res == "C")) {valid = 1; item = "";}
        if ((res == "q") || (res == "Q")) {return "quit";}
        if (valid == 0) {goto test_start;}
    }

binpathpoint:
    if (item == "")
    {
        while (! fileExists(item)) {
            cout << "Please write the " << program << " path, or drag it below (or q to quit): " << endl;
            cin >> item;
            item.erase(std::remove(item.begin(), item.end(), '\n'), item.end());
            if ((item == "q") || (item == "Q")) {cout << endl << endl; return "quit";}
            if (! fileExists(item))
            {
                cout << "Invalid file or program." << endl;
            }
            else {cout << program << " path: " << item << endl;}
        }
    }
    binpath = item;

    if (version_search == "") {
        cout << "hla-mapper does not test " << binname << " versions." << endl;
        return binpath;
    }
    item = GetStdoutFromCommand(version_search);

    int valid_version = 0;
    for (auto version : versions)
    {
        if (item.find(version.first) != std::string::npos) {valid_version = 1;}
    }

    if (valid_version == 1)
    {
        cout << "This version was tested with hla-mapper." << endl;
    }
    else {
        cout << "This version has not been tested with hla-mapper\nContinue anyway (y), quit (q), or return (r)?";
        cin >> item;
        item.erase(std::remove(item.begin(), item.end(), '\n'), item.end());
        int valid = 0;
        if ((item == "q") || (item == "Q")) {valid = 1; cout << endl << endl; return "quit"; }
        if ((item == "r") || (item == "R")) {valid = 1;item = ""; goto binpathpoint;}
        if ((item == "y") || (item == "Y")) {valid = 1;}
        if (valid == 0) {goto binpathpoint;}
    }
  
    return binpath;
 
}



void main_setup() {
    
    screen_message (screen_size, 0, "", 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);
    v_message = "Program:   " + Program_name + "::setup";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "Version:   " + Program_version + ", " + Program_date;
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);


    string homedir = getpwuid(getuid())->pw_dir;
    string configfile = homedir + "/.hla-mapper5";

	if (fileExists (configfile))
	{
		cout << "\033[2m" << "There is a configuration with this information:" << "\033[0m" << endl;
		cout << "" << endl;
		string out = GetStdoutFromCommand("cat " + configfile);
		cout << "\033[2m" << out << "\033[0m" << endl;
	}



    v_message = "\033[1mhla-mapper needs some third-party software. Here is a\033[0m";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    v_message = "\033[1mlist and their tested versions:\033[0m";
    screen_message (screen_size, 0, v_message, 1, v_quiet);
    screen_message (screen_size, 0, "", 1, v_quiet);


    v_message = tested_versions(samtools_versions, "Samtools");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(bcf_versions, "Bcftools");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(minimap_versions, "Minimap2");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(bwa_versions, "BWA");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(star_versions, "STAR aligner");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(freebayes_versions, "Freebayes");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(abra_versions, "ABRA2");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(whats_versions, "WhatsHap");
    screen_message (screen_size, 0, v_message, 1, v_quiet);

    v_message = tested_versions(hapcut_versions, "HapCUT2");
    screen_message (screen_size, 0, v_message, 1, v_quiet);


    cout << "" << endl;
    cout << "\033[1mShall we proceed with the setup process? yes (y) or close/cancel (c): \033[0m";
    string res = "";
    cin >> res;
    res.erase(std::remove(res.begin(), res.end(), '\n'), res.end());
    if ((res != "y") && (res != "Y")) 
    { 
        screen_message (screen_size, 0, "", 1, v_quiet);
        return;
    }


    string samtools = get_binpath_with_version (samtools_versions, "Samtools", "samtools", "samtools");
    if (samtools == "quit") {return;}

    string minimap = get_binpath_with_version (minimap_versions, "Minimap 2", "minimap2", "minimap2 --version");
    if (minimap == "quit") {return;}
 
    string bwa = get_binpath_with_version (bwa_versions, "BWA", "bwa", "bwa");
    if (bwa == "quit") {return;}
 
    string bcftools = get_binpath_with_version (bcf_versions, "Bcftools", "bcftools", "bcftools");
    if (bcftools == "quit") {return;}
 
    string freebayes = get_binpath_with_version (freebayes_versions, "Freebayes", "freebayes", "freebayes");
    if (freebayes == "quit") {return;}

    string whatshap = get_binpath_with_version (whats_versions, "WhatsHap", "whatshap", "whatshap --version");
    if (whatshap == "quit") {return;}

    string hapcut = get_binpath_with_version (hapcut_versions, "HAPCUT2", "hapcut2", "");
    if (hapcut == "quit") {return;}

    string extractHAIRS = get_binpath_with_version (hapcut_versions, "extractHAIRS from HAPCUT2", "extractHAIRS", "");
    if (extractHAIRS == "quit") {return;}

    string STAR = get_binpath_with_version (star_versions, "STAR aligner", "STAR", "STAR");
    if (STAR == "quit") {return;}

    string abra2= get_binpath_with_version (abra_versions, "ABRA2", "abra2", "abra2");
    if (abra2 == "quit") {return;}



	
// ********** Database  ************
    cout << endl;
    cout << "\033[1m**** Configuring the hla-mapper database ***\033[0m" << endl;
    string item = "";
    string db = "";
    if (item == "")
        {
            while (! fileExists(item)) {
                cout << "Write the database path, or drag it (or q to quit): " << endl;
                cin >> item;
                item.erase(std::remove(item.begin(), item.end(), '\n'), item.end());
                if ((item == "q") || (item == "Q"))  {cout << endl << endl; return;}
                if (! fileExists(item))
                    {
                        cout << "Invalid file or folder." << endl;
                    }
                else {cout << " database path: " << item << endl << endl;}
            }
        }
    db = item;


        
    cout << endl << endl;
    cout << "\033[1m**** Configuration list ***\033[0m" << endl;
    cout << "Samtools:    " << samtools << endl;
    cout << "Bcftools:    " << bcftools << endl;
    cout << "BWA:         " << bwa << endl;
    cout << "Minimap2:    " << minimap << endl;
    cout << "WhatsHap:    " << whatshap << endl;
    cout << "Freebayes:   " << freebayes << endl;
    cout << "STAR:        " << STAR << endl;
	cout << "HapCUT2      " << hapcut << endl;  
	cout << "extractHAIRs " << extractHAIRS << endl;  
	cout << "ABRA2        " << abra2 << endl;  
    cout << "Database:    " << db << endl;
    cout << endl;

    
    
write:
    cout << "\033[1mConfirm writing the configuration file? (y or n) \033[0m";
    cin >> item;
    item.erase(std::remove(item.begin(), item.end(), '\n'), item.end());
    int valid = 0;
    if (item == "n") {valid = 1; cout << endl << endl; return; }
    if (item == "y") {valid = 1;}
    if (valid == 0) {goto write;}
    
    
    
    ofstream myfile;
    myfile.open (configfile);
    myfile << "samtools=" + samtools + "\n";
    myfile << "bcftools=" + bcftools + "\n";
    myfile << "bwa=" + bwa + "\n";
    myfile << "minimap2=" + minimap + "\n";
    myfile << "whatshap=" + whatshap + "\n";
    myfile << "freebayes=" + freebayes + "\n";
    myfile << "hapcut2=" + hapcut + "\n";
    myfile << "extractHAIRs=" + extractHAIRS + "\n";
    myfile << "abra2=" + abra2 + "\n";
	myfile << "star=" + STAR + "\n";
    myfile << "db=" + db + "\n";
    myfile.close();
    cout << "\n";

	
    return;
}

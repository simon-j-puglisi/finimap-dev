#include <string>
#include <iostream>
#include <vector>
#include <algorithm>
#include "commands.hh"
#include "globals.hh"
#include "build_fmin.hh"
//#include "search_fmin.hh"
//#include "get_stats_fmin.hh"
//#include "get_stats_buckets.hh"
#include "search_fmin_batch.hh"
#include "build_filter.hh"



using namespace std;

#ifndef FINIMAP_VERSION
#define FINIMAP_VERSION "unknown"
#endif

static vector<string> commands = { "build-fmin", "build-filter", "search-fmin"};
void print_help(int argc, char** argv){
    (void) argc; // Unused parameter
    cerr << "Available commands: " << endl;
    for(string S : commands) cerr << "   " << argv[0] << " " << S << endl;
    cerr << "Running a command without arguments prints the usage instructions for the command." << endl;
}

int main(int argc, char** argv){

    if(argc == 1){
        print_help(argc, argv);
        return 1;
    }

    string command = argv[1];
    if(command == "--help" || command == "-h"){
        print_help(argc, argv);
        return 1;
    }
    if(command == "--version" || command == "version"){
        cout << "Finimap " << FINIMAP_VERSION << " (writes index format " << INDEX_FORMAT << " by default, reads formats 1 to " << MAX_INDEX_FORMAT << ")" << endl;
        return 0;
    }
    if(command == "build-fmin" || command == "build-filter" || command == "search-fmin")
        cerr << "Finimap " << FINIMAP_VERSION << endl;

    // Drop the first element of argv
    for(int64_t i = 1; i < argc; i++) argv[i-1] = argv[i];
    argc--;

    try{
        if(command == "build-fmin") {return build_fmin(argc, argv);}
        else if(command == "build-filter") {return build_filter(argc, argv);}
        else if(command == "search-fmin") {return search_fmin_batch(argc, argv);}
        // else if(command == "stats-fmin") {return get_stats_fmin(argc, argv);}
        // else if(command == "stats-b") {return get_stats_buckets(argc, argv);}
        else{
            throw std::runtime_error("Invalid command: " + command);
            return 1;
        }
    } catch (const std::runtime_error &e){
        std::cerr << "Runtime error: " << e.what() << '\n';
        return 1;
    } catch(const std::exception& e){
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }

}

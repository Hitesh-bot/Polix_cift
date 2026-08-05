#include <bits/stdc++.h>
#include <cstdlib>

using namespace std;

extern "C" int * run_sumt(const double *, const bool *, int, double, double);
extern "C" void free_res(int *);

vector <bool> sumt(const double * lc, const bool * mask, int len, double threshold) {
    
    vector <bool> past_flags(len, false);
    
    for(int s=1; s<9; ++s) {
        
        int window = (1<<s);
        if (window > len) break;
        
        vector <bool> curr_flags(past_flags);
        double z = 0;

        for(int i = 0, cnt = 0; i < len; ++i) {
            if(cnt >= window && z >= (cnt * threshold)) {
                for(int j = i-window; j < i; ++j) 
                    if(!mask[j]) curr_flags[j] = true;
            }
            if(!mask[i] && !past_flags[i]) {
                z += lc[i];
                cnt++;
            }
            if(i >= window && !mask[i-window] && !past_flags[i-window]) {
                z -= lc[i-window];
                cnt--;
            }
        }

        past_flags = curr_flags;
    }
    return past_flags;
}

int * run_sumt(const double * lc, const bool * mask, int len, double med, double mad) {

    int curr_factor = 3;
    vector <vector<bool>> flag_array;

    while(true) {

        double threshold = med + curr_factor * mad;
        vector <bool> curr_flag = sumt(lc, mask, len, threshold);
        flag_array.push_back(curr_flag);
        curr_factor += 2;
        
        if(accumulate(curr_flag.begin(), curr_flag.end(), 0) == 0) break;

        if(flag_array.size() > 2 && flag_array[flag_array.size()-1] == flag_array[flag_array.size()-2]) break;

    }
    int * res = (int *) malloc(len * sizeof(int));
    for(int i=0; i<len; ++i) {
        res[i] = 0;
        for(vector<bool> flags: flag_array) res[i] += flags[i];
    }
    return res;
}

void free_res(int * res) {
    free(res);
}

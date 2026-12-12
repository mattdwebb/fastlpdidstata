*! _fastlpdid_cached 0.1.0 -- assignment-specific scalar inference from prepared primitives
program define _fastlpdid_cached, rclass
    version 16
    syntax [if] [in], CACHE(name) CLuster(varname numeric) GVAR(varname numeric) ///
        WINDOW(numlist integer min=2 max=2) [NATIVE WEIGHTing(string)]
    capture mata: _flp_prepared_version()
    if _rc {
        quietly findfile fastlpdid_prepared.mata
        quietly run "`r(fn)'"
    }
    marksample use
    if "`weighting'"=="" local weighting reweighted
    if !inlist("`weighting'","reweighted","variance") exit 198
    local low : word 1 of `window'
    local high : word 2 of `window'
    local start=max(0,`low')
    tempname ans
    mata: _flp_cached("`cache'","`cluster'","`gvar'","`use'",("`weighting'"=="reweighted"),("`native'"!=""),"`ans'")
    if missing(`ans'[1,1]) exit 498
    return scalar estimate=`ans'[1,1]
    return scalar native_se=`ans'[1,2]
    return scalar native_df=.
    if "`weighting'"=="variance" | colsof(`cache')==5 return scalar native_df=`ans'[1,4]-1
    return local target_label "`weighting' pooled LP-DiD ATT [`start',`high']"
    return local native_method "LP-DiD native CR1 or RA CR0"
    return scalar N=`ans'[1,3]
    return scalar N_clust=`ans'[1,4]
end

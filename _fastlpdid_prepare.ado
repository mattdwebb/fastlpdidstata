*! _fastlpdid_prepare 0.1.0 -- immutable pooled-outcome and covariate-lag primitives
program define _fastlpdid_prepare, rclass sortpreserve
    version 16
    syntax varlist(numeric min=1), UNIT(varname) TIME(varname numeric) ///
        CLuster(varname numeric) WINDOW(numlist integer min=2 max=2) CACHE(name) [COVLag(integer 1)]
    capture mata: _flp_prepared_version()
    if _rc {
        quietly findfile fastlpdid_prepared.mata
        quietly run "`r(fn)'"
    }
    if !inlist(`covlag',0,1) exit 198
    local low : word 1 of `window'
    local high : word 2 of `window'
    if `low'>`high' | `high'<0 exit 198
    local start=max(0,`low')
    gettoken y xs : varlist
    preserve
    tempvar uid prior endpoint pooled
    quietly egen long `uid'=group(`unit')
    quietly isid `uid' `time'
    assert !missing(`time',`cluster') & `time'==floor(`time')
    bysort `uid' (`time'): assert `cluster'==`cluster'[1]
    quietly xtset `uid' `time', delta(1)
    quietly generate double `prior'=L.`time'
    if `high'==0 quietly generate double `endpoint'=`time'
    else quietly generate double `endpoint'=F`high'.`time'
    quietly generate double `pooled'=0
    forvalues h=`start'/`high' {
        if `h'==0 quietly replace `pooled'=`pooled'+`y'
        else quietly replace `pooled'=`pooled'+F`h'.`y'
    }
    quietly replace `pooled'=`pooled'/(`high'-`start'+1)-L.`y'
    local cachedx
    foreach x of local xs {
        tempvar xx
        if `covlag' quietly generate double `xx'=L.`x'
        else quietly generate double `xx'=`x'
        local cachedx `cachedx' `xx'
    }
    quietly mkmat `cluster' `time' `prior' `endpoint' `pooled' `cachedx', matrix(`cache')
    return scalar source_N=_N
    restore
end

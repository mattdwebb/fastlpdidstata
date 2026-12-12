version 16
clear all
set more off
set type double
adopath ++ "."
set obs 1600
generate long state=ceil(_n/80)
generate int time=mod(floor((_n-1)/10),8)+1
generate long id=(state-1)*10+mod(_n-1,10)+1
generate double g=cond(state<=2,4,cond(state<=4,6,0))
generate double x1=sin(id*.31+time*.7)
generate double x2=cos(id*.13-time*.4)
generate double y=state*.1+time*.2+.8*x1-.4*x2+sin(state*time*.2)+cos(id*time*.17)
generate double w=.5+mod(_n,17)/10
foreach adjusted in 0 1 {
    local cv
    local co
    if `adjusted' {
        local cv x1 x2
        local co covariates(x1 x2)
    }
    _fastlpdid_prepare y `cv', unit(id) time(time) cluster(state) window(0 2) cache(P)
    forvalues omit=0/20 {
        preserve
        quietly keep if state!=`omit'
        quietly fastlpdid y, unit(id) time(time) cluster(state) gvar(g) window(0 2) inference(native) `co'
        scalar B=e(estimate)
        scalar S=e(native_se)
        restore
        quietly _fastlpdid_cached if state!=`omit', cache(P) cluster(state) gvar(g) window(0 2) native
        assert reldif(r(estimate),scalar(B))<1e-10
        assert reldif(r(native_se),scalar(S))<1e-10
        preserve
        quietly keep if state!=`omit'
        quietly fastlpdid y, unit(id) time(time) cluster(state) gvar(g) window(0 2) inference(point) scalaronly `co'
        assert reldif(e(estimate),scalar(B))<1e-10
        assert missing(e(native_se))
        assert "`e(horizon_output)'"=="not requested; pooled scalar only"
        restore
    }
}
display "PREPARED_LPDID_REGRESSION_PASS"

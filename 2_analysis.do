* 2_analysis.do
* Primary analyses on the analytic sample.
* A. Poisson pseudo-maximum likelihood models of transport distance and time with agency x rurality x year
*    strata (single-term and fully interacted models), adjusted mean additional distance and time,
*    rurality-standardized access contrasts, linear model with the same strata, wild cluster bootstrap by
*    agency, and access contrasts within each rurality level.
* B. Delivery outcomes among patients with a labor impression, and response times.
* Input: work/pool.dta (1_sample.do). Requires ppmlhdfe, reghdfe, ftools, boottest (SSC).
* Output: work/std_*.dta, work/within_rurality.dta, work/deliv_*.dta, work/response_times.dta

clear all
set more off
version 16
set varabbrev off

* Set root to the project folder that contains Data/ and Desert/
global root "/path/to/project"
global data "$root/Data"
global v2   "$root/Desert"
capture log close
log using "$v2/logs/2_analysis.log", replace text

capture which boottest
if _rc capture noisily ssc install boottest

global covars "d_mcd3_2 d_mcd3_3 d_mcd3_9 d_age_2 d_age_3 d_age_4 d_race_2 d_race_3 d_race_4 d_race_5 d_svi_2 d_svi_3 d_svi_4 d_svi_5"
global tsat "treat t_r2 t_r3 t_m2 t_m3 t_m9 t_r2m2 t_r2m3 t_r3m2 t_r3m3"
global drm "d_r2m2 d_r2m3 d_r3m2 d_r3m3"
global WFIX ""

program define mkterms
    quietly {
        forvalues k = 2/3 {
            gen byte t_r`k' = treat * (ruca3 == `k')
            gen byte t_m`k' = treat * (mcd3 == `k')
        }
        gen byte t_m9 = treat * (mcd3 == 9)
        forvalues r = 2/3 {
            forvalues m = 2/3 {
                gen byte t_r`r'm`m' = t_r`r' * (mcd3 == `m')
                gen byte d_r`r'm`m' = (ruca3 == `r') * (mcd3 == `m')
            }
        }
        foreach l in 2 3 9 {
            gen byte d_mcd3_`l' = (mcd3 == `l')
        }
        forvalues l = 2/4 {
            gen byte d_age_`l' = (age_group == `l')
        }
        forvalues l = 2/5 {
            gen byte d_race_`l' = (race5 == `l')
            gen byte d_svi_`l' = (svi_q_m == `l')
        }
    }
end

* After ppmlhdfe with d(fe): fitted mean, individual additional outcome (_d) and the gradient
* columns of a weighted sum of _d with respect to the coefficients, stratum effects profiled out
program define prepmodel
    syntax, BVARS(string) XVARS(string)
    foreach v in mu wc _b_sum _d {
        capture drop `v'
    }
    capture drop _G_*
    quietly {
        predict double mu, mu
        sort cell
        by cell: gen double wc = sum(mu)
        by cell: replace wc = wc[_N]
        gen double _b_sum = 0
        foreach v of local bvars {
            local bj = 0
            capture local bj = _b[`v']
            if missing(`bj') local bj = 0
            replace _b_sum = _b_sum + `bj' * `v'
        }
        gen double _d = mu * (1 - exp(-_b_sum))
        local K : word count `xvars'
        matrix V = e(V)
        matrix Vx = J(`K', `K', 0)
        global Glist ""
        local j = 0
        tempvar m
        foreach v of local xvars {
            local ++j
            local isb : list v in bvars
            by cell: gen double `m' = sum(mu * `v')
            by cell: replace `m' = `m'[_N]
            gen double _G_`j' = cond(`isb', mu, _d) * `v' - _d * `m' / wc
            drop `m'
            global Glist "$Glist _G_`j'"
            local rj = rownumb(V, "`v'")
            local k = 0
            foreach u of local xvars {
                local ++k
                local ck = colnumb(V, "`u'")
                if `rj' < . & `ck' < . matrix Vx[`j', `k'] = V[`rj', `ck']
            }
        }
    }
end

* Weighted sum of _d and its delta-method standard error
program define estw, rclass
    syntax varname
    tempvar p
    tempname g v
    quietly {
        gen double `p' = `varlist' * _d
        summarize `p', meanonly
        local est = r(sum)
        matrix vecaccum `g' = `varlist' $Glist, noconstant
        matrix `v' = `g' * Vx * `g''
    }
    return scalar est = `est'
    return scalar se = sqrt(`v'[1, 1])
end

program define postw
    args variant oc model estimand wvar np nc
    estw `wvar'
    local z = invnormal(0.975)
    post pr ("`variant'") ("`oc'") ("`model'") ("`estimand'") (r(est)) (r(est) - `z' * r(se)) (r(est) + `z' * r(se)) (`np') (`nc')
end

* Fits the single-term and fully interacted models on the data in memory and posts the estimates
program define runvariant
    syntax name(name=vname) [, COVARS(string) OUTcomes(string) CELLS KEEPD]
    if "`outcomes'" == "" local outcomes "miles t_transport"
    if "`covars'" == "" local covars "$covars"
    quietly {
        tempvar a0 a1
        bysort cell: egen long `a1' = total(treat == 1)
        bysort cell: egen long `a0' = total(treat == 0)
        keep if `a1' > 0 & `a0' > 0
    }
    foreach y of local outcomes {
        local oc = cond("`y'" == "miles", "miles", "minutes")
        display as text _n "=== `vname' `oc' single term"
        ppmlhdfe `y' treat `covars', absorb(cell) d(fe) vce(cluster agency_n)
        prepmodel, bvars(treat) xvars(treat `covars')
        tempvar P w c
        quietly {
            gen byte `P' = treat == 1 & e(sample)
            count if `P'
            local np = r(N)
            count if treat == 0 & e(sample)
            local nc = r(N)
            gen double `w' = `P' / `np'
        }
        postw `vname' `oc' single overall `w' `np' `nc'
        drop fe `w' `P'

        display as text _n "=== `vname' `oc' fully interacted"
        ppmlhdfe `y' $tsat $drm `covars', absorb(cell) d(fe) vce(cluster agency_n)
        if "`cells'" != "" {
            capture noisily testparm t_r2m2 t_r2m3 t_r3m2 t_r3m3
            if !_rc post pt ("`vname'") ("`oc'") ("three-way term") (r(chi2)) (r(df)) (r(p))
        }
        prepmodel, bvars($tsat) xvars($tsat $drm `covars')
        quietly {
            gen byte `P' = treat == 1 & e(sample)
            count if `P'
            local np = r(N)
            count if treat == 0 & e(sample)
            local nc = r(N)
            count if `P' & mcd3 != 9
            local NP = r(N)
            forvalues r = 1/3 {
                count if `P' & ruca3 == `r' & mcd3 != 9
                local w`r' = r(N) / `NP'
                forvalues m = 1/3 {
                    count if `P' & ruca3 == `r' & mcd3 == `m'
                    local n`r'`m' = r(N)
                }
                local n`r'nf = `n`r'2' + `n`r'3'
            }
            * Fixed rurality weights of the primary sample, when supplied
            if "$WFIX" != "" {
                forvalues r = 1/3 {
                    local w`r' = ${WF`r'}
                }
            }
            forvalues m = 1/3 {
                capture drop _ws`m'
                gen double _ws`m' = 0
                local ok`m' 1
                forvalues r = 1/3 {
                    if `n`r'`m'' > 0 {
                        replace _ws`m' = _ws`m' + `w`r'' / `n`r'`m'' if `P' & ruca3 == `r' & mcd3 == `m'
                    }
                    else if `w`r'' > 0 {
                        local ok`m' 0
                    }
                }
            }
            capture drop _wsnf
            gen double _wsnf = 0
            local oknf 1
            forvalues r = 1/3 {
                if `n`r'nf' > 0 {
                    replace _wsnf = _wsnf + `w`r'' / `n`r'nf' if `P' & ruca3 == `r' & inlist(mcd3, 2, 3)
                }
                else if `w`r'' > 0 {
                    local oknf 0
                }
            }
        }
        local names "std_full std_modlow std_desert"
        forvalues m = 1/3 {
            local nm : word `m' of `names'
            if `ok`m'' postw `vname' `oc' saturated `nm' _ws`m' `np' `nc'
        }
        if `oknf' postw `vname' `oc' saturated std_nonfull _wsnf `np' `nc'
        if `ok1' & `ok2' {
            quietly gen double `c' = _ws2 - _ws1
            postw `vname' `oc' saturated d_modlow_full `c' `np' `nc'
            drop `c'
        }
        if `ok1' & `ok3' {
            quietly gen double `c' = _ws3 - _ws1
            postw `vname' `oc' saturated d_desert_full `c' `np' `nc'
            drop `c'
        }
        if `ok2' & `ok3' {
            quietly gen double `c' = _ws3 - _ws2
            postw `vname' `oc' saturated d_desert_modlow `c' `np' `nc'
            drop `c'
        }
        if `ok1' & `oknf' {
            quietly gen double `c' = _wsnf - _ws1
            postw `vname' `oc' saturated d_nonfull_full `c' `np' `nc'
            drop `c'
        }
        if "`cells'" != "" {
            forvalues m = 1/3 {
                quietly count if `P' & mcd3 == `m'
                local nm = r(N)
                quietly count if treat == 0 & e(sample) & mcd3 == `m'
                local nm0 = r(N)
                quietly gen double `c' = (`P' & mcd3 == `m') / `nm'
                postw `vname' `oc' saturated own_mix_`m' `c' `nm' `nm0'
                drop `c'
                forvalues r = 1/3 {
                    if `n`r'`m'' > 0 {
                        quietly count if treat == 0 & e(sample) & ruca3 == `r' & mcd3 == `m'
                        local n0 = r(N)
                        quietly gen double `c' = (`P' & ruca3 == `r' & mcd3 == `m') / `n`r'`m''
                        postw `vname' `oc' saturated cell_`r'_`m' `c' `n`r'`m'' `n0'
                        drop `c'
                    }
                }
            }
        }
        if "`keepd'" != "" {
            quietly gen double d_`oc' = _d if `P'
        }
        drop fe `P'
    }
end

* ---------------------------------------------------------------------------------------------
* A. Rurality-standardized contrasts, linear model, and contrasts within rurality
* ---------------------------------------------------------------------------------------------
postfile pr str12 variant str8 outcome str10 model str18 estimand double (est lo hi n_preg n_cmp) ///
    using "$v2/work/std_estimates.dta", replace
postfile pt str12 variant str8 outcome str30 test double (stat df p) using "$v2/work/std_tests.dta", replace
use "$v2/work/pool.dta" if main, clear
mkterms
runvariant primary, cells keepd
preserve
keep if treat == 1
keep pcrid agencyid agency_n year ruca3 mcd3 d_miles d_minutes miles t_transport
save "$v2/work/std_individual.dta", replace
restore

* ---------------------------------------------------------------------------------------------
* Linear model with the same strata and wild cluster bootstrap by agency
* ---------------------------------------------------------------------------------------------
quietly count if treat == 1 & mcd3 != 9
local NP = r(N)
forvalues r = 2/3 {
    quietly count if treat == 1 & mcd3 != 9 & ruca3 == `r'
    local w`r' : display %12.10f r(N) / `NP'
}
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    reghdfe `y' treat $covars, absorb(cell) vce(cluster agency_n)
    quietly count if treat == 1 & e(sample)
    local np = r(N)
    quietly count if treat == 0 & e(sample)
    local nc = r(N)
    lincom treat
    post pr ("primary") ("`oc'") ("ols") ("overall") (r(estimate)) (r(lb)) (r(ub)) (`np') (`nc')
    reghdfe `y' $tsat $drm $covars, absorb(cell) vce(cluster agency_n)
    local base "treat + `w2' * t_r2 + `w3' * t_r3"
    local c2 "t_m2 + `w2' * t_r2m2 + `w3' * t_r3m2"
    local c3 "t_m3 + `w2' * t_r2m3 + `w3' * t_r3m3"
    lincom `base'
    post pr ("primary") ("`oc'") ("ols") ("std_full") (r(estimate)) (r(lb)) (r(ub)) (`np') (`nc')
    lincom `base' + `c2'
    post pr ("primary") ("`oc'") ("ols") ("std_modlow") (r(estimate)) (r(lb)) (r(ub)) (`np') (`nc')
    lincom `base' + `c3'
    post pr ("primary") ("`oc'") ("ols") ("std_desert") (r(estimate)) (r(lb)) (r(ub)) (`np') (`nc')
    lincom `c2'
    post pr ("primary") ("`oc'") ("ols") ("d_modlow_full") (r(estimate)) (r(lb)) (r(ub)) (`np') (`nc')
    lincom `c3'
    post pr ("primary") ("`oc'") ("ols") ("d_desert_full") (r(estimate)) (r(lb)) (r(ub)) (`np') (`nc')
    lincom (`c3') - (`c2')
    post pr ("primary") ("`oc'") ("ols") ("d_desert_modlow") (r(estimate)) (r(lb)) (r(ub)) (`np') (`nc')
    forvalues r = 1/3 {
        forvalues m = 1/3 {
            local lc "treat"
            if `r' > 1 local lc "`lc' + t_r`r'"
            if `m' > 1 local lc "`lc' + t_m`m'"
            if `r' > 1 & `m' > 1 local lc "`lc' + t_r`r'm`m'"
            lincom `lc'
            post pr ("primary") ("`oc'") ("ols") ("cell_`r'_`m'") (r(estimate)) (r(lb)) (r(ub)) (.) (.)
        }
    }
    capture noisily testparm t_r2m2 t_r2m3 t_r3m2 t_r3m3
    if !_rc post pt ("primary") ("`oc'") ("ols three-way term") (r(F)) (r(df)) (r(p))
    foreach k in 2 3 {
        capture noisily boottest `c`k'' = 0, cluster(agency_n) reps(999) seed(20261202) nograph
        if !_rc {
            matrix CI = r(CI)
            post pt ("primary") ("`oc'") ("wild boot m`k'-full: lo hi p") (CI[1, 1]) (CI[1, 2]) (r(p))
        }
    }
}

postclose pr
postclose pt

* Access contrasts within each rurality level
postfile pw str8 outcome str8 model byte ruca str16 contrast double (est lo hi p) using "$v2/work/within_rurality.dta", replace
use "$v2/work/pool.dta" if main, clear
mkterms
local z = invnormal(0.975)
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    ppmlhdfe `y' $tsat $drm $covars, absorb(cell) d(fe) vce(cluster agency_n)
    prepmodel, bvars($tsat) xvars($tsat $drm $covars)
    tempvar P
    quietly gen byte `P' = treat == 1 & e(sample)
    forvalues r = 1/3 {
        forvalues m = 1/3 {
            quietly count if `P' & ruca3 == `r' & mcd3 == `m'
            local n`m' = r(N)
        }
        foreach k in 21 31 32 {
            local a = substr("`k'", 1, 1)
            local b = substr("`k'", 2, 1)
            local nm = cond("`k'" == "21", "modlow_full", cond("`k'" == "31", "desert_full", "desert_modlow"))
            tempvar c
            quietly gen double `c' = (`P' & ruca3 == `r' & mcd3 == `a') / `n`a'' - (`P' & ruca3 == `r' & mcd3 == `b') / `n`b''
            estw `c'
            local e = r(est)
            local s = r(se)
            post pw ("`oc'") ("poisson") (`r') ("`nm'") (`e') (`e' - `z' * `s') (`e' + `z' * `s') (2 * normal(-abs(`e' / `s')))
            drop `c'
        }
    }
    drop fe `P'

    reghdfe `y' $tsat $drm $covars, absorb(cell) vce(cluster agency_n)
    forvalues r = 1/3 {
        foreach k in 21 31 32 {
            local a = substr("`k'", 1, 1)
            local b = substr("`k'", 2, 1)
            local nm = cond("`k'" == "21", "modlow_full", cond("`k'" == "31", "desert_full", "desert_modlow"))
            local la "t_m`a'"
            if `r' > 1 local la "`la' + t_r`r'm`a'"
            if `b' == 1 local lc "`la'"
            else {
                local lb "t_m`b'"
                if `r' > 1 local lb "`lb' + t_r`r'm`b'"
                local lc "(`la') - (`lb')"
            }
            lincom `lc'
            post pw ("`oc'") ("ols") (`r') ("`nm'") (r(estimate)) (r(lb)) (r(ub)) (r(p))
        }
    }
}
postclose pw

* ---------------------------------------------------------------------------------------------
* B. Delivery outcomes among pregnant transports with a labor impression: counts, agencies with events,
*    models adjusted for age and year and fully adjusted, at-risk denominator, any EMS-attended delivery
* ---------------------------------------------------------------------------------------------
use "$v2/work/pool.dta" if main & treat == 1 & labor == 1 & mcd3 != 9, clear
gen byte deliv_any = (deliv_transit == 1 | deliv_scene == 1)
gen byte atrisk = !(deliv_scene == 1 | deliv_before == 1)
gen byte deliv_transit_ar = deliv_transit if atrisk
gen byte nonfull = mcd3 >= 2

postfile pc str12 outcome byte mcd double (events n risk1000 n_agencies_events) using "$v2/work/deliv_counts.dta", replace
foreach y in transit transit_ar any scene before {
    foreach m in 0 1 2 3 {
        local cond "!missing(deliv_`y')"
        if `m' > 0 local cond "`cond' & mcd3 == `m'"
        quietly count if `cond'
        local n = r(N)
        quietly count if `cond' & deliv_`y' == 1
        local e = r(N)
        tempvar tg
        egen byte `tg' = tag(agency_n) if `cond' & deliv_`y' == 1
        quietly count if `tg' == 1
        post pc ("`y'") (`m') (`e') (`n') (1000 * `e' / `n') (r(N))
        drop `tg'
    }
}
postclose pc

postfile pb str12 outcome str8 model str8 stat byte level double (est lo hi p) using "$v2/work/deliv_models.dta", replace
local a_minimal "i.age_group i.year"
local a_full "i.age_group i.year i.ruca3 i.race5 i.svi_q_m"
foreach y in transit transit_ar any scene before {
    foreach mod in minimal full {
        capture noisily poisson deliv_`y' i.nonfull `a_`mod'', vce(cluster agency_n)
        if !_rc {
            lincom 1.nonfull
            post pb ("`y'") ("`mod'") ("rr_nf") (1) (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        }
        capture noisily poisson deliv_`y' i.mcd3 `a_`mod'', vce(cluster agency_n)
        if !_rc {
            foreach l in 2 3 {
                lincom `l'.mcd3
                post pb ("`y'") ("`mod'") ("rr") (`l') (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
            }
            lincom 3.mcd3 - 2.mcd3
            post pb ("`y'") ("`mod'") ("rr_3v2") (3) (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
            capture noisily margins mcd3, post
            if !_rc {
                forvalues l = 1/3 {
                    lincom `l'.mcd3
                    post pb ("`y'") ("`mod'") ("risk") (`l') (1000 * r(estimate)) (1000 * r(lb)) (1000 * r(ub)) (.)
                }
                foreach l in 2 3 {
                    lincom `l'.mcd3 - 1.mcd3
                    post pb ("`y'") ("`mod'") ("rd") (`l') (1000 * r(estimate)) (1000 * r(lb)) (1000 * r(ub)) (r(p))
                }
            }
        }
    }
}
postclose pb

* Response time (dispatch to arrival on scene) by access, labor transports
postfile pq str10 group byte mcd double (n mean p25 p50 p75 p90) using "$v2/work/response_times.dta", replace
forvalues m = 1/3 {
    quietly summarize t_response if mcd3 == `m', detail
    post pq ("labor") (`m') (r(N)) (r(mean)) (r(p25)) (r(p50)) (r(p75)) (r(p90))
}
use "$v2/work/pool.dta" if main & mcd3 != 9, clear
forvalues t = 0/1 {
    forvalues m = 1/3 {
        quietly summarize t_response if mcd3 == `m' & treat == `t', detail
        local g = cond(`t' == 1, "pregnant", "comparison")
        post pq ("`g'") (`m') (r(N)) (r(mean)) (r(p25)) (r(p50)) (r(p75)) (r(p90))
    }
}
postclose pq

log close

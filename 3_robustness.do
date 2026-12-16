* 3_robustness.do
* Sensitivity and robustness analyses.
* 1. Sensitivity of the additional distance and time to covariates, large agencies, extreme values,
*    age range, psychiatric comparison transports, comparison definition, and pregnant subtype.
* 2. Agencies serving more than one access category. 3. Descriptive additions (agencies per cell,
*    distribution, Social Vulnerability Index by group). 4. Additional transport hours per agency-year.
* 5. Documented reason for the choice of destination. 6. Inference clustered by census division and
*    pregnant x census division and pregnant x agency characteristics. 7. Delivery checks (denominator,
*    dose-response, rurality, large agencies, census division). 8. Linear contrast of not full vs full
*    access, additive contrasts within agencies, additional deliveries in absolute numbers.
* Input: work/pool.dta (1_sample.do), work/std_individual.dta (2_analysis.do), raw ESO tables.
* Output: csv files in results/robust

clear all
set more off
version 16
set varabbrev off

* Set root to the project folder that contains Data/ and Desert/
global root "/path/to/project"
global data "$root/Data"
global v2   "$root/Desert"
capture mkdir "$v2/results/robust"
capture log close
log using "$v2/logs/3_robustness.log", replace text

capture which boottest
if _rc capture noisily ssc install boottest

global covars "d_mcd3_2 d_mcd3_3 d_mcd3_9 d_age_2 d_age_3 d_age_4 d_race_2 d_race_3 d_race_4 d_race_5 d_svi_2 d_svi_3 d_svi_4 d_svi_5"
global covars_norace "d_mcd3_2 d_mcd3_3 d_mcd3_9 d_age_2 d_age_3 d_age_4 d_svi_2 d_svi_3 d_svi_4 d_svi_5"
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

postfile pr str12 variant str8 outcome str10 model str18 estimand double (est lo hi n_preg n_cmp) ///
    using "$v2/work/robust_estimates.dta", replace
postfile pt str12 variant str8 outcome str30 test double (stat df p) using "$v2/work/robust_tests.dta", replace
postfile pn str40 item double (v1 v2 v3) using "$v2/work/robust_notes.dta", replace

* ---------------------------------------------------------------------------------------------
* 1. Sensitivity analyses
* ---------------------------------------------------------------------------------------------
use "$v2/work/pool.dta" if main, clear
mkterms

* Percentile 99 of each outcome and the 10 largest agencies in the primary sample
_pctile miles, p(99)
local p99_miles = r(r1)
_pctile t_transport, p(99)
local p99_min = r(r1)
post pn ("p99 miles, p99 minutes") (`p99_miles') (`p99_min') (.)
preserve
contract agency_n
gsort -_freq
gen long rank = _n
keep if rank <= 10
quietly summarize _freq
post pn ("10 largest agencies: transports") (r(sum)) (.) (.)
keep agency_n
tempfile big
save `big'
restore
preserve
merge m:1 agency_n using `big', keep(match) nogenerate
quietly count if treat == 1
post pn ("10 largest agencies: pregnant") (r(N)) (.) (.)
restore

* ---------------------------------------------------------------------------------------------
* Model variants
* ---------------------------------------------------------------------------------------------
* Covariates: without race and ethnicity
preserve
runvariant norace, covars($covars_norace)
restore
* Without the 10 largest agencies
preserve
merge m:1 agency_n using `big', keep(master) nogenerate
runvariant nobig10
restore
* Top 1% of each outcome removed within each rurality x access x group cell, and records with a value of 0 removed
foreach y in miles t_transport {
    preserve
    bysort ruca3 mcd3 treat: egen double p99c = pctile(`y'), p(99)
    keep if `y' <= p99c
    drop p99c
    runvariant trim1, outcomes(`y')
    restore
}
preserve
keep if miles > 0
runvariant nozero, outcomes(miles)
restore
preserve
keep if t_transport > 0
runvariant nozero, outcomes(t_transport)
restore

* Comparison group and population definitions
use "$v2/work/pool.dta" if main & age >= 18, clear
mkterms
runvariant age18
use "$v2/work/pool.dta" if main & !psych, clear
mkterms
runvariant nopsych
use "$v2/work/pool.dta", clear
mkterms
runvariant loosecmp
* Pregnant subtypes against the same comparison group
forvalues s = 1/3 {
    use "$v2/work/pool.dta" if main & (treat == 0 | subtype == `s'), clear
    mkterms
    runvariant subtype`s'
}

* ---------------------------------------------------------------------------------------------
* 2. Agencies with pregnant transports in more than one access category: ratio of the
*    pregnant-to-comparison ratio (not full access vs full access), with agency x pregnant effects
* ---------------------------------------------------------------------------------------------
use "$v2/work/pool.dta" if main & mcd3 != 9, clear
mkterms
egen byte tagam = tag(agency_n mcd3) if treat == 1
bysort agency_n: egen byte ncat = total(tagam)
gen byte multi = ncat >= 2
egen byte taga = tag(agency_n)
quietly count if taga
local nag = r(N)
quietly count if taga & multi
post pn ("agencies, of which in 2+ access categories") (`nag') (r(N)) (.)
quietly count if treat == 1 & multi
post pn ("pregnant transports in multi-access agencies") (r(N)) (.) (.)
postfile pm str8 outcome str24 model str10 term double (ratio lo hi n_preg n_agencies) using "$v2/work/robust_within.dta", replace
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    foreach mod in all multi multi_agencyfe {
        local cond = cond("`mod'" == "all", "1", "multi")
        local abs = cond("`mod'" == "multi_agencyfe", "cell agency_n#treat", "cell")
        capture noisily ppmlhdfe `y' treat t_r2 t_r3 t_m2 t_m3 $covars if `cond', absorb(`abs') vce(cluster agency_n)
        if !_rc {
            quietly count if treat == 1 & e(sample)
            local np = r(N)
            quietly count if taga & `cond'
            local na = r(N)
            foreach t in t_m2 t_m3 {
                capture lincom `t'
                if !_rc post pm ("`oc'") ("`mod'") ("`t'") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (`np') (`na')
            }
        }
    }
}
postclose pm

* ---------------------------------------------------------------------------------------------
* 3. Descriptive additions on the primary sample
* ---------------------------------------------------------------------------------------------
use "$v2/work/pool.dta" if main, clear

* Agencies with pregnant transports by access category and by rurality and access
postfile pa byte (ruca mcd) double (n_agencies n_pregnant n_comparison) using "$v2/work/robust_agencies.dta", replace
foreach m in 1 2 3 9 {
    forvalues r = 0/3 {
        local cond "mcd3 == `m'"
        if `r' > 0 local cond "`cond' & ruca3 == `r'"
        tempvar tg
        egen byte `tg' = tag(agency_n) if treat == 1 & `cond'
        quietly count if `tg' == 1
        local na = r(N)
        quietly count if treat == 1 & `cond'
        local n1 = r(N)
        quietly count if treat == 0 & `cond'
        post pa (`r') (`m') (`na') (`n1') (r(N))
        drop `tg'
    }
}
postclose pa

* Distribution of the outcomes, zeros, and heaping
postfile pd str8 outcome byte (treat mcd) double (n mean p25 p50 p75 p90 p99 n_zero pct_integer pct_mult5) ///
    using "$v2/work/robust_distribution.dta", replace
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    forvalues t = 0/1 {
        foreach m in 0 1 2 3 {
            local cond "treat == `t'"
            if `m' > 0 local cond "`cond' & mcd3 == `m'"
            quietly summarize `y' if `cond', detail
            local n = r(N)
            local mean = r(mean)
            local p25 = r(p25)
            local p50 = r(p50)
            local p75 = r(p75)
            local p90 = r(p90)
            local p99 = r(p99)
            quietly count if `cond' & `y' == 0
            local nz = r(N)
            quietly count if `cond' & `y' == round(`y')
            local pint = 100 * r(N) / `n'
            quietly count if `cond' & `y' > 0 & mod(`y', 5) == 0
            post pd ("`oc'") (`t') (`m') (`n') (`mean') (`p25') (`p50') (`p75') (`p90') (`p99') (`nz') (`pint') (100 * r(N) / `n')
        }
    }
}
postclose pd
capture noisily {
    histogram miles if miles <= 60, by(treat, note("")) width(1) percent xtitle("Loaded distance, miles")
    graph export "$v2/results/robust/hist_miles.png", replace width(1600)
}

* Overall SVI of the scene tract by group, rurality, and access
postfile ps byte (ruca mcd treat) double (n mean sd pct_q4 pct_q34) using "$v2/work/robust_svi.dta", replace
forvalues r = 1/3 {
    forvalues m = 1/3 {
        forvalues t = 0/1 {
            local cond "ruca3 == `r' & mcd3 == `m' & treat == `t'"
            quietly summarize rpl_themes if `cond'
            local n = r(N)
            local mean = r(mean)
            local sd = r(sd)
            quietly count if `cond'
            local all = r(N)
            quietly count if `cond' & svi_q_m == 4
            local q4 = 100 * r(N) / `all'
            quietly count if `cond' & inlist(svi_q_m, 3, 4)
            post ps (`r') (`m') (`t') (`n') (`mean') (`sd') (`q4') (100 * r(N) / `all')
        }
    }
}
postclose ps

* ---------------------------------------------------------------------------------------------
* 4. Additional transport time of pregnant transports relative to all transport time of the agency
* ---------------------------------------------------------------------------------------------
tempfile acc agmin
local have 0
foreach y in 2023 2024 {
    quietly describe using "$data/`y'_ESO_Incident_v3.dta", short
    local N = r(N)
    forvalues first = 1(2000000)`N' {
        local last = min(`first' + 1999999, `N')
        quietly {
            use agencyid runtype unitdisposition disposition crewdisposition transportdisposition transportmethod ///
                depart_scene_time at_destination_time in `first'/`last' using "$data/`y'_ESO_Incident_v3.dta", clear
            keep if inlist(runtype, "911 response", "emergency response (primary response area)", ///
                "emergency response (mutual aid)", "emergency response (intercept)", "app - emergency response")
            keep if strpos(transportdisposition, "transport by this ems unit") == 1 ///
                | (transportdisposition == "" & inlist(disposition, "transported lights/siren", ///
                "transported no lights/siren", "transported lights/siren, downgraded", "transported no lights/siren, upgraded"))
            keep if !inlist(crewdisposition, "initiated primary care and transferred to another ems crew", ///
                "provided care supporting primary ems crew") & strpos(transportmethod, "air") != 1
            gen double t = (at_destination_time - depart_scene_time) / 60000
            keep if inrange(t, 0, 180)
            gen int year = `y'
            collapse (sum) tot_min = t (count) n_transports = t, by(agencyid year)
            if `have' append using `acc'
            save `acc', replace
            local have 1
        }
    }
}
collapse (sum) tot_min n_transports, by(agencyid year)
save `agmin'
save "$v2/work/agency_minutes.dta", replace

use "$v2/work/std_individual.dta", clear
postfile ph str24 item byte mcd double (v1 v2 v3 v4) using "$v2/work/robust_hours.dta", replace
* Total additional hours by access category of the transport (2 years)
foreach m in 1 2 3 9 {
    quietly summarize d_minutes if mcd3 == `m'
    local h = r(sum) / 60
    local n = r(N)
    quietly summarize t_transport if mcd3 == `m'
    post ph ("total_hours_by_access") (`m') (`h') (`n') (r(sum) / 60) (.)
}
* Agency-years classified by the access category of most of their pregnant transports
gen byte one = 1
gen byte nf = inlist(mcd3, 2, 3)
gen byte ds = mcd3 == 3
collapse (sum) add_min = d_minutes n_preg = one n_nf = nf n_ds = ds, by(agencyid year)
merge 1:1 agencyid year using `agmin', keep(master match) nogenerate
gen double pct = 100 * add_min / tot_min
gen byte grp = cond(n_ds / n_preg > 0.5, 3, cond(n_nf / n_preg > 0.5, 2, 1))
forvalues g = 1/3 {
    quietly summarize pct if grp == `g', detail
    post ph ("pct_of_agency_minutes") (`g') (r(N)) (r(p50)) (r(p75)) (r(p90))
    quietly summarize add_min if grp == `g', detail
    post ph ("add_hours_agency_year") (`g') (r(N)) (r(p50) / 60) (r(p75) / 60) (r(p90) / 60)
    quietly summarize add_min if grp == `g'
    local a = r(sum)
    quietly summarize tot_min if grp == `g'
    post ph ("pooled_pct") (`g') (100 * `a' / r(sum)) (`a' / 60) (r(sum) / 60) (.)
}
postclose ph

postclose pr
postclose pt
postclose pn

* ---------------------------------------------------------------------------------------------
* 5. Reason for the choice of destination
* ---------------------------------------------------------------------------------------------
* 5.1 Reasons for the destination, one record per transport of the primary sample
* ---------------------------------------------------------------------------------------------
use pcrid main using "$v2/work/pool.dta" if main, clear
drop main
tempfile ids reasons
save `ids'
local have 0
foreach y in 2023 2024 {
    use pcrid transporteddueto using "$data/`y'_ESO_Incident_TransportDueTo.dta", clear
    rename transporteddueto transportdueto
    merge m:1 pcrid using `ids', keep(match) nogenerate
    if `have' append using `reasons'
    save `reasons', replace
    local have 1
}
replace transportdueto = lower(strtrim(transportdueto))
tab transportdueto, missing
gen byte r_closest  = transportdueto == "closest facility"
gen byte r_patient  = transportdueto == "patient's choice"
gen byte r_family   = transportdueto == "family choice"
gen byte r_physic   = transportdueto == "patient's physician's choice"
gen byte r_protocol = transportdueto == "protocol"
gen byte r_special  = transportdueto == "regional specialty center"
gen byte r_divers   = transportdueto == "diversion"
gen byte r_meddir   = transportdueto == "on-line/on-scene medical direction"
gen byte r_insur    = transportdueto == "insurance"
gen byte r_law      = transportdueto == "law enforcement"
gen byte r_other    = transportdueto == "other"
gen byte r_any      = transportdueto != ""
collapse (max) r_*, by(pcrid)
save `reasons', replace

use "$v2/work/pool.dta" if main, clear
merge 1:1 pcrid using `reasons', keep(master match) nogenerate
foreach v of varlist r_* {
    replace `v' = 0 if missing(`v')
}
egen byte n_reasons = rowtotal(r_closest r_patient r_family r_physic r_protocol r_special r_divers r_meddir r_insur r_law r_other)
* 1 closest facility only, 2 closest facility with another reason, 3 other reasons only, 4 not recorded
gen byte dest = cond(r_closest & n_reasons == 1, 1, cond(r_closest, 2, cond(r_any, 3, 4)))
gen byte closest_only = dest == 1
gen byte closest_any = inlist(dest, 1, 2)
save "$v2/work/dest_pool.dta", replace

* ---------------------------------------------------------------------------------------------
* 5.2 Proportions by group and access, and by rurality and access among pregnant transports
* ---------------------------------------------------------------------------------------------
postfile pp str10 group byte ruca byte mcd str14 item double (n k pct) using "$v2/work/dest_props.dta", replace
foreach t in 1 0 {
    local g = cond(`t', "pregnant", "comparison")
    foreach m in 0 1 2 3 9 {
        local c "treat == `t'"
        if `m' > 0 local c "`c' & mcd3 == `m'"
        quietly count if `c'
        local n = r(N)
        quietly count if `c' & dest != 4
        local nr = r(N)
        forvalues d = 1/4 {
            quietly count if `c' & dest == `d'
            post pp ("`g'") (0) (`m') ("dest`d'") (`n') (r(N)) (100 * r(N) / `n')
        }
        quietly count if `c' & closest_only
        post pp ("`g'") (0) (`m') ("cl_only_rec") (`nr') (r(N)) (100 * r(N) / `nr')
        quietly count if `c' & closest_any
        post pp ("`g'") (0) (`m') ("cl_any_rec") (`nr') (r(N)) (100 * r(N) / `nr')
        foreach v in patient family physic protocol special divers meddir insur law other {
            quietly count if `c' & r_`v' & dest != 4
            post pp ("`g'") (0) (`m') ("`v'") (`nr') (r(N)) (100 * r(N) / `nr')
        }
    }
}
forvalues r = 1/3 {
    foreach m in 1 2 3 {
        foreach t in 1 0 {
            local g = cond(`t', "pregnant", "comparison")
            quietly count if treat == `t' & ruca3 == `r' & mcd3 == `m' & dest != 4
            local nr = r(N)
            quietly count if treat == `t' & ruca3 == `r' & mcd3 == `m' & closest_only
            post pp ("`g'") (`r') (`m') ("cl_only_rec") (`nr') (r(N)) (100 * r(N) / `nr')
            quietly count if treat == `t' & ruca3 == `r' & mcd3 == `m' & closest_any
            post pp ("`g'") (`r') (`m') ("cl_any_rec") (`nr') (r(N)) (100 * r(N) / `nr')
        }
    }
}
postclose pp

* Adjusted risk ratios of going to the closest facility among records with a recorded reason
postfile pq str10 group str12 outcome str8 contrast double (est lo hi p) using "$v2/work/dest_rr.dta", replace
foreach t in 1 0 {
    local g = cond(`t', "pregnant", "comparison")
    foreach y in closest_only closest_any {
        capture noisily poisson `y' i.mcd3 i.ruca3 i.year if treat == `t' & dest != 4 & mcd3 != 9, vce(cluster agency_n)
        if !_rc {
            foreach l in 2 3 {
                lincom `l'.mcd3
                post pq ("`g'") ("`y'") ("`l'v1") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
            }
            lincom 3.mcd3 - 2.mcd3
            post pq ("`g'") ("`y'") ("3v2") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        }
    }
}
* Pregnant against comparison: ratio of the pregnant-to-comparison ratio by access
foreach y in closest_only closest_any {
    capture noisily poisson `y' i.treat##i.mcd3 i.ruca3 i.year if dest != 4 & mcd3 != 9, vce(cluster agency_n)
    if !_rc {
        lincom 1.treat
        post pq ("both") ("`y'") ("preg_m1") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        foreach l in 2 3 {
            lincom 1.treat + 1.treat#`l'.mcd3
            post pq ("both") ("`y'") ("preg_m`l'") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        }
    }
}
postclose pq

* ---------------------------------------------------------------------------------------------
* 5.3 Additional distance and time restricted to the closest facility in both groups
*    Standardized with the rurality mix of pregnant transports of the primary sample
*    (and, as a check, with the mix of the restricted sample)
* ---------------------------------------------------------------------------------------------
postfile pr str12 variant str8 outcome str10 model str18 estimand double (est lo hi n_preg n_cmp) ///
    using "$v2/work/dest_estimates.dta", replace
postfile pt str12 variant str8 outcome str30 test double (stat df p) using "$v2/work/dest_tests.dta", replace

quietly count if treat == 1 & mcd3 != 9
local NP = r(N)
forvalues r = 1/3 {
    quietly count if treat == 1 & mcd3 != 9 & ruca3 == `r'
    global WF`r' = r(N) / `NP'
}
display "Primary rurality weights: $WF1 $WF2 $WF3"

foreach s in only any {
    use "$v2/work/dest_pool.dta" if closest_`s', clear
    mkterms
    global WFIX "1"
    preserve
    runvariant cl_`s', cells
    restore
    global WFIX ""
    runvariant cl_`s'_own
}
postclose pr
postclose pt

use "$v2/work/dest_pool.dta" if dest != 4 & mcd3 != 9, clear
postfile pq str12 outcome str10 model str10 contrast double (est lo hi p) using "$v2/work/dest_rr_test.dta", replace
foreach y in closest_only closest_any {
    * a: rurality and year as in the descriptive model; b: pregnancy effect also allowed to vary by rurality
    foreach mod in a b {
        local extra = cond("`mod'" == "a", "i.ruca3", "i.treat##i.ruca3")
        poisson `y' i.treat##i.mcd3 `extra' i.year, vce(cluster agency_n)
        foreach l in 2 3 {
            lincom 1.treat#`l'.mcd3
            post pq ("`y'") ("`mod'") ("rrr_`l'v1") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        }
        lincom 1.treat#3.mcd3 - 1.treat#2.mcd3
        post pq ("`y'") ("`mod'") ("rrr_3v2") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        testparm 1.treat#2.mcd3 1.treat#3.mcd3
        post pq ("`y'") ("`mod'") ("joint_chi2") (r(chi2)) (r(df)) (.) (r(p))
    }
}
postclose pq

* ---------------------------------------------------------------------------------------------
* 6. Inference clustered by census division; adjustment for agency characteristics
* ---------------------------------------------------------------------------------------------
* Census division of the scene
use pcrid division using "$data/2023_ESO_Urbanicity_GeographicRegion.dta", clear
capture confirm string variable division
if _rc {
    decode division, gen(div_s)
    drop division
    rename div_s division
}
tempfile d23 d24 div
save `d23'
import delimited using "$data/2024_ESO_Urbanicity_GeographicRegion.csv", varnames(1) stringcols(1) clear
keep pcrid division
append using `d23'
replace division = lower(strtrim(division))
bysort pcrid: keep if _n == 1
save `div'

use "$v2/work/pool.dta" if main, clear
merge 1:1 pcrid using `div', keep(master match) nogenerate
tab division treat, missing
keep if division != ""
encode division, gen(div_n)
mkterms
* Strata must be nested in one division for the division-clustered model: keep modal division of the agency
bysort agency_n division: gen long nd = _N
bysort agency_n (nd division): gen str30 div_ag = division[_N]
egen byte tagad = tag(agency_n division)
bysort agency_n: egen byte ndiv = total(tagad)
egen byte taga = tag(agency_n)
tab ndiv if taga
encode div_ag, gen(divag_n)

postfile pd str8 outcome str22 contrast str14 method double (est lo hi p n_clusters) using "$v2/work/division_boot.dta", replace
quietly count if treat == 1 & mcd3 != 9
local NP = r(N)
forvalues r = 2/3 {
    quietly count if treat == 1 & mcd3 != 9 & ruca3 == `r'
    local w`r' : display %12.10f r(N) / `NP'
}
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    * Overall
    reghdfe `y' treat $covars, absorb(cell) vce(cluster divag_n)
    local nclu = e(N_clust)
    lincom treat
    post pd ("`oc'") ("overall") ("cluster div") (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`nclu')
    foreach wt in webb rademacher {
        capture noisily boottest treat = 0, cluster(divag_n) weight(`wt') reps(9999) seed(20261202) nograph
        if !_rc {
            matrix CI = r(CI)
            post pd ("`oc'") ("overall") ("wild `wt'") (.) (CI[1, 1]) (CI[1, 2]) (r(p)) (`nclu')
        }
    }
    * Fully interacted, standardized contrasts
    reghdfe `y' $tsat $drm $covars, absorb(cell) vce(cluster divag_n)
    local c2 "t_m2 + `w2' * t_r2m2 + `w3' * t_r3m2"
    local c3 "t_m3 + `w2' * t_r2m3 + `w3' * t_r3m3"
    local c32 "t_m3 + `w2' * t_r2m3 + `w3' * t_r3m3 - t_m2 - `w2' * t_r2m2 - `w3' * t_r3m2"
    foreach k in 2 3 32 {
        local nm = cond(`k' == 2, "modlow_full", cond(`k' == 3, "desert_full", "desert_modlow"))
        lincom `c`k''
        post pd ("`oc'") ("`nm'") ("cluster div") (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`nclu')
        foreach wt in webb rademacher {
            capture noisily boottest `c`k'' = 0, cluster(divag_n) weight(`wt') reps(9999) seed(20261202) nograph
            if !_rc {
                matrix CI = r(CI)
                post pd ("`oc'") ("`nm'") ("wild `wt'") (.) (CI[1, 1]) (CI[1, 2]) (r(p)) (`nclu')
            }
        }
    }
}
postclose pd

* Access contrasts allowing the pregnant indicator to vary by census division and agency characteristics
preserve
use agencyid agencystatus agencytype agencylevelofservice using "$data/2023_ESO_Agency.dta", clear
gen int year = 2023
tempfile ag
save `ag'
use agencyid agencystatus agencytype agencylevelofservice using "$data/2024_ESO_Agency.dta", clear
gen int year = 2024
append using `ag'
foreach v in agencystatus agencytype agencylevelofservice {
    replace `v' = lower(strtrim(`v'))
}
gen byte ag_type = cond(inlist(agencytype, "fire department", "fire"), 1, cond(agencytype == "community,non-profit", 2, ///
    cond(agencytype == "governmental,nonfire", 3, cond(agencytype == "private,non-hospital", 4, cond(agencytype == "hospital", 5, 6)))))
gen byte ag_staff = cond(agencystatus == "non-volunteer", 1, cond(agencystatus == "mixed", 2, cond(agencystatus == "volunteer", 3, 4)))
gen byte ag_level = cond(strpos(agencylevelofservice, "paramedic") > 0, 1, cond(inlist(agencylevelofservice, "", "."), 3, 2))
bysort agencyid year: keep if _n == 1
keep agencyid year ag_type ag_staff ag_level
save `ag', replace
restore
merge m:1 agencyid year using `ag', keep(master match) nogenerate
replace ag_type = 6 if missing(ag_type)
replace ag_staff = 4 if missing(ag_staff)
replace ag_level = 3 if missing(ag_level)
tab ag_type treat
tab ag_staff treat
tab ag_level treat
postfile pg str8 outcome str20 model str16 contrast double (est lo hi p) using "$v2/work/robust_agencychar.dta", replace
local x_base ""
local x_division "1.treat#i.divag_n"
local x_agency "1.treat#i.ag_type 1.treat#i.ag_staff 1.treat#i.ag_level"
local x_both "`x_division' `x_agency'"
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    foreach mod in base division agency both {
        reghdfe `y' $tsat $drm $covars `x_`mod'', absorb(cell) vce(cluster agency_n)
        local k2 "t_m2 + `w2' * t_r2m2 + `w3' * t_r3m2"
        local k3 "t_m3 + `w2' * t_r2m3 + `w3' * t_r3m3"
        lincom `k2'
        post pg ("`oc'") ("`mod'") ("modlow_full") (r(estimate)) (r(lb)) (r(ub)) (r(p))
        lincom `k3'
        post pg ("`oc'") ("`mod'") ("desert_full") (r(estimate)) (r(lb)) (r(ub)) (r(p))
        lincom (`k3') - (`k2')
        post pg ("`oc'") ("`mod'") ("desert_modlow") (r(estimate)) (r(lb)) (r(ub)) (r(p))
    }
}
postclose pg

* ---------------------------------------------------------------------------------------------
* 7. Delivery checks
* ---------------------------------------------------------------------------------------------
postfile pk str14 check str16 model str14 level double (est lo hi p events n) using "$v2/work/delivery_checks.dta", replace

* 7.1 Denominator coverage: crew deliveries among pregnant transports with and without a labor impression
use "$v2/work/pool.dta" if main & treat == 1, clear
foreach y in transit scene {
    forvalues l = 0/1 {
        quietly count if labor == `l'
        local n = r(N)
        quietly count if labor == `l' & deliv_`y' == 1
        post pk ("coverage") ("`y'") ("labor`l'") (.) (.) (.) (.) (r(N)) (`n')
    }
}

* Ten largest agencies of the primary sample
use agency_n main using "$v2/work/pool.dta" if main, clear
contract agency_n
gsort -_freq
keep in 1/10
keep agency_n
tempfile big
save `big'

use "$v2/work/pool.dta" if main & treat == 1 & labor == 1 & mcd3 != 9, clear
merge 1:1 pcrid using `div', keep(master match) nogenerate
encode division, gen(div_n)
gen byte nonfull = mcd3 >= 2
local adj "i.age_group i.year i.ruca3 i.race5 i.svi_q_m"

* 7.2 Dose-response by transport distance and by transport time (crude risks and adjusted RR)
egen byte dcat = cut(miles), at(0 5 10 20 30 10000) icodes
egen byte tcat = cut(t_transport), at(0 10 20 30 45 10000) icodes
foreach v in dcat tcat {
    levelsof `v', local(lev)
    foreach l of local lev {
        quietly count if `v' == `l'
        local n = r(N)
        quietly count if `v' == `l' & deliv_transit == 1
        post pk ("dose_`v'") ("crude") ("`l'") (1000 * r(N) / `n') (.) (.) (.) (r(N)) (`n')
    }
    poisson deliv_transit i.`v' i.age_group i.year i.race5 i.svi_q_m, vce(cluster agency_n)
    foreach l of local lev {
        if `l' > 0 {
            lincom `l'.`v'
            post pk ("dose_`v'") ("adj_rr") ("`l'") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (.) (.)
        }
    }
}
gen double miles10 = miles / 10
poisson deliv_transit c.miles10 i.age_group i.year i.race5 i.svi_q_m, vce(cluster agency_n)
lincom miles10
post pk ("dose_trend") ("per10miles") ("") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (.) (.)
poisson deliv_transit c.miles10 i.nonfull `adj', vce(cluster agency_n)
lincom miles10
post pk ("dose_trend") ("per10mi_adjacc") ("") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (.) (.)
lincom 1.nonfull
post pk ("dose_trend") ("nonfull_adjmi") ("") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (.) (.)

* 7.3 Not full vs full access within each rurality level
forvalues r = 1/3 {
    forvalues f = 0/1 {
        quietly count if ruca3 == `r' & nonfull == `f'
        local n = r(N)
        quietly count if ruca3 == `r' & nonfull == `f' & deliv_transit == 1
        post pk ("rurality") ("counts") ("r`r'_nf`f'") (1000 * r(N) / `n') (.) (.) (.) (r(N)) (`n')
    }
}
poisson deliv_transit i.nonfull##i.ruca3 i.age_group i.year i.race5 i.svi_q_m, vce(cluster agency_n)
forvalues r = 1/3 {
    if `r' == 1 lincom 1.nonfull
    else lincom 1.nonfull + 1.nonfull#`r'.ruca3
    post pk ("rurality") ("adj_rr") ("r`r'") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (.) (.)
}
testparm 1.nonfull#i.ruca3
post pk ("rurality") ("interaction") ("") (r(chi2)) (r(df)) (.) (r(p)) (.) (.)

* 7.4 Main model, without the 10 largest agencies
preserve
merge m:1 agency_n using `big', keep(master) nogenerate
quietly count
local n = r(N)
quietly count if deliv_transit == 1
local e = r(N)
poisson deliv_transit i.nonfull `adj', vce(cluster agency_n)
lincom 1.nonfull
post pk ("nobig10") ("adj_rr") ("") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (`e') (`n')
restore

* 7.5 Inference clustered by census division (9 clusters)
poisson deliv_transit i.nonfull `adj', vce(cluster agency_n)
lincom 1.nonfull
post pk ("division") ("agency_cluster") ("") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (.) (.)
poisson deliv_transit i.nonfull `adj', vce(cluster div_n)
lincom 1.nonfull
post pk ("division") ("div_cluster") ("") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (.) (.)
capture noisily boottest 1.nonfull, cluster(div_n) weight(webb) reps(9999) seed(20261206) nograph
if !_rc {
    matrix CI = r(CI)
    post pk ("division") ("score_boot_webb") ("") (.) (exp(CI[1, 1])) (exp(CI[1, 2])) (r(p)) (.) (.)
}
regress deliv_transit i.nonfull `adj', vce(cluster div_n)
lincom 1.nonfull
post pk ("division") ("lpm_rd1000") ("") (1000 * r(estimate)) (1000 * r(lb)) (1000 * r(ub)) (r(p)) (.) (.)
capture noisily boottest 1.nonfull, cluster(div_n) weight(webb) reps(9999) seed(20261206) nograph
if !_rc {
    matrix CI = r(CI)
    post pk ("division") ("lpm_wild_webb") ("") (.) (1000 * CI[1, 1]) (1000 * CI[1, 2]) (r(p)) (.) (.)
}

postclose pk

* ---------------------------------------------------------------------------------------------
* 8. Linear contrasts, agencies serving more than one access category, absolute numbers
* ---------------------------------------------------------------------------------------------
postfile pa str10 block str8 outcome str22 model str22 term double (est lo hi p n1 n2) using "$v2/work/additions.dta", replace

* 8.1 Linear model: not full minus full access, standardized to the rurality mix of pregnant transports
use "$v2/work/pool.dta" if main, clear
mkterms
gen byte nf = inlist(mcd3, 2, 3)
gen byte t_nf = treat * nf
forvalues r = 2/3 {
    gen byte t_r`r'nf = t_r`r' * nf
    gen byte d_r`r'nf = (ruca3 == `r') * nf
}
quietly count if treat == 1 & mcd3 != 9
local NP = r(N)
forvalues r = 2/3 {
    quietly count if treat == 1 & mcd3 != 9 & ruca3 == `r'
    local w`r' : display %12.10f r(N) / `NP'
}
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    reghdfe `y' treat t_r2 t_r3 t_nf t_m9 t_r2nf t_r3nf d_r2nf d_r3nf $covars, absorb(cell) vce(cluster agency_n)
    lincom t_nf + `w2' * t_r2nf + `w3' * t_r3nf
    post pa ("ols_nf") ("`oc'") ("linear, standardized") ("nonfull - full") (r(estimate)) (r(lb)) (r(ub)) (r(p)) (e(N)) (.)
}

* 8.2 Agencies with pregnant transports in more than one access category: additive contrasts (linear model)
drop if mcd3 == 9
egen byte tagam = tag(agency_n mcd3) if treat == 1
bysort agency_n: egen byte ncat = total(tagam)
gen byte multi = ncat >= 2
foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    foreach mod in all multi multi_agencyfe {
        local cond = cond("`mod'" == "all", "1", "multi")
        local abs = cond("`mod'" == "multi_agencyfe", "cell agency_n#treat", "cell")
        reghdfe `y' treat t_r2 t_r3 t_m2 t_m3 $covars if `cond', absorb(`abs') vce(cluster agency_n)
        quietly count if treat == 1 & e(sample)
        local np = r(N)
        foreach t in t_m2 t_m3 {
            lincom `t'
            post pa ("within") ("`oc'") ("`mod'") ("`t'") (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`np') (e(N_clust))
        }
        lincom t_m3 - t_m2
        post pa ("within") ("`oc'") ("`mod'") ("t_m3 - t_m2") (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`np') (e(N_clust))
    }
}

* 8.3 Deliveries: additional events in absolute numbers and extended denominator
use "$v2/work/pool.dta" if main & treat == 1 & mcd3 != 9, clear
gen byte deliv_any = (deliv_transit == 1 | deliv_scene == 1)
gen byte nonfull = mcd3 >= 2
gen byte labor_ext = (labor == 1 | deliv_any == 1)
local adj "i.age_group i.year i.ruca3 i.race5 i.svi_q_m"
foreach y in transit any {
    * Attributable events: predicted events as observed minus predicted events with full access,
    * among the transports of each access category (standardized to the covariates of that category)
    preserve
    keep if labor == 1
    poisson deliv_`y' i.mcd3 `adj', vce(cluster agency_n)
    estimates store dm
    foreach l in 2 3 23 {
        local cond = cond(`l' == 23, "inlist(mcd3, 2, 3)", "mcd3 == `l'")
        local nm = cond(`l' == 23, "additional, nonfull", "additional, mcd `l'")
        quietly count if `cond'
        local n = r(N)
        margins if `cond', at((asobserved) _all) at(mcd3 = 1) post
        lincom `n' * (1._at - 2._at)
        post pa ("deliv_abs") ("`y'") ("attributable, 2 y") ("`nm'") (r(estimate)) (r(lb)) (r(ub)) (r(p)) (`n') (.)
        estimates restore dm
    }
    restore
    foreach s in labor labor_ext {
        local cond "`s' == 1"
        quietly count if `cond'
        local n = r(N)
        quietly count if `cond' & deliv_`y' == 1
        local e = r(N)
        poisson deliv_`y' i.nonfull `adj' if `cond', vce(cluster agency_n)
        lincom 1.nonfull
        post pa ("deliv_sens") ("`y'") ("`s'") ("RR nonfull vs full") (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p)) (`n') (`e')
    }
}
postclose pa

* Export
foreach f in robust_estimates robust_tests robust_notes robust_within robust_agencies robust_distribution robust_svi ///
    robust_hours dest_props dest_rr dest_estimates dest_tests dest_rr_test division_boot robust_agencychar ///
    delivery_checks additions {
    use "$v2/work/`f'.dta", clear
    export delimited using "$v2/results/robust/`f'.csv", replace
}

log close

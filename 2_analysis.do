* 2_analysis.do
* Models on work/analytic.dta. Requires ppmlhdfe, reghdfe and ftools (SSC).
* Output: work/models_excess.dta, work/models_tests.dta, work/models_birth.dta

clear all
set more off
version 16
set varabbrev off

* Set v2 to the Desert/v2 folder of the project
global v2 "/path/to/project/Desert/v2"
capture log close
log using "$v2/logs/2_analysis.log", replace text

use "$v2/work/analytic.dta", clear

* Pregnant indicator by rurality and by county access (reference: urban, full access)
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

* Covariate indicators, first level of each variable as reference
local covars ""
foreach v in mcd3 age_group race5 svi_q_m {
    quietly levelsof `v', local(lev)
    gettoken ref lev : lev
    foreach l of local lev {
        gen byte d_`v'_`l' = (`v' == `l')
        local covars "`covars' d_`v'_`l'"
    }
}

* Adjusted mean excess among the pregnant transports in sel(): mean of mu - mu * exp(-b),
* where b is the sum of the pregnant terms (bvars). Delta-method SE over all regressors
* (xvars), with the stratum effects profiled out. Uses mu and its stratum total wc.
program define excess
    syntax varname, SEL(string) BVARS(string) XVARS(string)
    tempvar s b d ga tag p q
    quietly {
        gen byte `s' = (`sel') & e(sample)
        gen double `b' = 0
        foreach v of local bvars {
            replace `b' = `b' + _b[`v'] * `v'
        }
        gen double `d' = mu * (1 - exp(-`b'))
        summarize `varlist' if `s', meanonly
        local n = r(N)
        c_local n_preg = r(N)
        c_local mean_preg = r(mean)
        summarize `d' if `s', meanonly
        c_local exc = r(mean)
        egen double `ga' = total(`d' * `s' / `n'), by(cell)
        egen byte `tag' = tag(cell)
        local K : word count `xvars'
        matrix g = J(1, `K', 0)
        matrix V = e(V)
        matrix Vx = J(`K', `K', 0)
        local j = 0
        foreach v of local xvars {
            local ++j
            local isb : list v in bvars
            gen double `p' = cond(`isb', mu, `d') * `v' * `s' / `n'
            egen double `q' = total(mu * `v'), by(cell)
            replace `q' = `q' * `ga' / wc * `tag'
            summarize `p', meanonly
            local direct = r(sum)
            summarize `q', meanonly
            matrix g[1, `j'] = `direct' - r(sum)
            drop `p' `q'
            local k = 0
            foreach w of local xvars {
                local ++k
                local rj = rownumb(V, "`v'")
                local ck = colnumb(V, "`w'")
                if `rj' < . & `ck' < . matrix Vx[`j', `k'] = V[`rj', `ck']
            }
        }
        matrix var = g * Vx * g'
        c_local se = sqrt(var[1, 1])
    }
end

* Posts one row: counts, mean ratio from the coefficients in lc (if given) and adjusted mean excess
program define row
    args model oc y r m cond bvars xvars lc
    local z = invnormal(0.975)
    foreach s in e l u {
        local `s' .
    }
    if "`lc'" != "" {
        quietly lincom `lc'
        local e = exp(r(estimate))
        local l = exp(r(lb))
        local u = exp(r(ub))
    }
    excess `y', sel(treat == 1 & `cond') bvars(`bvars') xvars(`xvars')
    quietly count if e(sample) & treat == 0 & `cond'
    post pe ("`model'") ("`oc'") (`r') (`m') (`n_preg') (r(N)) (`mean_preg') (`e') (`l') (`u') ///
        (`exc') (`exc' - `z' * `se') (`exc' + `z' * `se')
end

postfile pe str9 model str8 outcome byte (ruca mcd) double (n_preg n_cmp mean_preg ratio ratio_lo ratio_hi exc exc_lo exc_hi) ///
    using "$v2/work/models_excess.dta", replace
postfile pw str9 model str8 outcome str22 test double (chi2 df p) using "$v2/work/models_tests.dta", replace

* Main model: pregnant indicator. Joint model: adds pregnant x rurality and pregnant x access.
* Saturated model: adds pregnant x rurality x access and the rurality x access terms.
local t_main "treat"
local t_joint "treat t_r2 t_r3 t_m2 t_m3 t_m9"
local t_saturated "`t_joint' t_r2m2 t_r2m3 t_r3m2 t_r3m3"
local x_main "`t_main' `covars'"
local x_joint "`t_joint' `covars'"
local x_saturated "`t_saturated' d_r2m2 d_r2m3 d_r3m2 d_r3m3 `covars'"

foreach y in miles t_transport {
    local oc = cond("`y'" == "miles", "miles", "minutes")
    foreach mod in main joint saturated {
        ppmlhdfe `y' `x_`mod'', absorb(cell) d(fe) vce(cluster agency_n)
        predict double mu, mu
        egen double wc = total(mu), by(cell)
        if "`mod'" == "main" row main `oc' `y' 0 0 "1" "`t_main'" "`x_main'" "treat"
        if "`mod'" == "joint" {
            forvalues k = 1/3 {
                row joint `oc' `y' 0 `k' "mcd3 == `k'" "`t_joint'" "`x_joint'"
                row joint `oc' `y' `k' 0 "ruca3 == `k'" "`t_joint'" "`x_joint'"
            }
            testparm t_r2 t_r3
            post pw ("joint") ("`oc'") ("pregnant x rurality") (r(chi2)) (r(df)) (r(p))
            testparm t_m2 t_m3
            post pw ("joint") ("`oc'") ("pregnant x access") (r(chi2)) (r(df)) (r(p))
        }
        if "`mod'" == "saturated" {
            testparm t_r2m2 t_r2m3 t_r3m2 t_r3m3
            post pw ("saturated") ("`oc'") ("three-way term") (r(chi2)) (r(df)) (r(p))
        }
        if "`mod'" != "main" {
            forvalues r = 1/3 {
                forvalues m = 1/3 {
                    local lc "treat"
                    if `r' > 1 local lc "`lc' + t_r`r'"
                    if `m' > 1 local lc "`lc' + t_m`m'"
                    if `r' > 1 & `m' > 1 & "`mod'" == "saturated" local lc "`lc' + t_r`r'm`m'"
                    row `mod' `oc' `y' `r' `m' "ruca3 == `r' & mcd3 == `m'" "`t_`mod''" "`x_`mod''" "`lc'"
                }
            }
        }
        drop fe mu wc
    }
}
postclose pe
postclose pw

* Delivery before hospital arrival among pregnant transports with a labor impression:
* risk ratios by county access and per level of lower access, unadjusted and adjusted
use "$v2/work/analytic.dta" if treat == 1 & labor == 1 & mcd3 != 9, clear
postfile pb str8 outcome str10 model str6 stat byte level double (est lo hi p) using "$v2/work/models_birth.dta", replace
local a_unadjusted ""
local a_adjusted "i.age_group i.year"
foreach y in transit scene before {
    foreach mod in unadjusted adjusted {
        poisson deliv_`y' c.mcd3 `a_`mod'', vce(cluster agency_n)
        lincom mcd3
        post pb ("`y'") ("`mod'") ("trend") (0) (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        poisson deliv_`y' i.mcd3 `a_`mod'', vce(cluster agency_n)
        foreach l in 2 3 {
            lincom `l'.mcd3
            post pb ("`y'") ("`mod'") ("rr") (`l') (exp(r(estimate))) (exp(r(lb))) (exp(r(ub))) (r(p))
        }
    }
    * Adjusted risks and risk differences per 1,000 by marginal standardization
    margins mcd3, post
    forvalues l = 1/3 {
        lincom `l'.mcd3
        post pb ("`y'") ("adjusted") ("risk") (`l') (1000 * r(estimate)) (1000 * r(lb)) (1000 * r(ub)) (.)
    }
    foreach l in 2 3 {
        lincom `l'.mcd3 - 1.mcd3
        post pb ("`y'") ("adjusted") ("rd") (`l') (1000 * r(estimate)) (1000 * r(lb)) (1000 * r(ub)) (r(p))
    }
}
postclose pb

log close

* 3_tables.do
* Tables of the manuscript (Table 1 to 4) and of the supplement (eTable 1 to 7).
* Input: files in work/ from 1_sample.do and 2_analysis.do. Output: one .xlsx per table in results/

clear all
set more off
version 16
set varabbrev off

* Set v2 to the Desert/v2 folder of the project
global v2 "/path/to/project/Desert/v2"
capture log close
log using "$v2/logs/3_tables.log", replace text

* Posts the number of transports and mean (SD) age of one column
program define tabhead
    args col cond
    quietly summarize age if `cond'
    post pt (1) ("Transports, No.") ("") (`col') (string(r(N), "%12.0fc"))
    post pt (2) ("Age, mean (SD), y") ("") (`col') (string(r(mean), "%4.1f") + " (" + string(r(sd), "%4.1f") + ")")
end

* Posts No. (%) by level of each categorical variable for one column
program define tabcat
    args col cond base vars
    quietly count if `cond'
    local N = r(N)
    local o = `base'
    foreach v of local vars {
        local o = 10 * (floor(`o' / 10) + 1)
        local vl : variable label `v'
        quietly levelsof `v', local(lev)
        foreach l of local lev {
            local ++o
            local ll : label (`v') `l'
            quietly count if `cond' & `v' == `l'
            post pt (`o') ("`vl', No. (%)") ("`ll'") (`col') (string(r(N), "%12.0fc") + " (" + string(100 * r(N) / `N', "%4.1f") + ")")
        }
    }
end

* Estimate (95% CI) as text
program define cistr
    args new est lo hi fmt sep
    gen str30 `new' = string(`est', "`fmt'") + " (" + string(`lo', "`fmt'") + "`sep'" + string(`hi', "`fmt'") + ")" if !missing(`est')
end

* P value as text
program define pstr
    args new p
    gen str6 `new' = cond(`p' < .001, "<.001", cond(`p' < .01, substr(string(`p', "%5.3f"), 2, .), substr(string(`p', "%4.2f"), 2, .))) if !missing(`p')
end

* Value labels for results files
program define labs
    label define lruca 1 "Urban" 2 "Large rural" 3 "Small or isolated rural", replace
    label define lmcd 1 "Full access" 2 "Moderate or low access" 3 "Maternity care desert", replace
end

tempfile t

* Table 1. Characteristics of pregnant transports by rurality and county access
use "$v2/work/analytic.dta" if treat == 1 & mcd3 != 9, clear
gen byte col = 3 * (ruca3 - 1) + mcd3
postfile pt int ord str70 variable str40 level byte col str24 value using `t', replace
forvalues c = 1/9 {
    tabhead `c' "col == `c'"
    tabcat `c' "col == `c'" 10 "age_group race5 svi_q_m"
    local o = 100
    foreach v of varlist rpl_themes rpl_theme1 rpl_theme2 rpl_theme3 rpl_theme4 {
        local ++o
        local vl : variable label `v'
        quietly summarize `v' if col == `c'
        post pt (`o') ("Social Vulnerability Index percentile, mean (SD)") ("`vl'") (`c') ///
            (string(r(mean), "%4.2f") + " (" + string(r(sd), "%4.2f") + ")")
    }
    tabcat `c' "col == `c'" 200 "crew"
}
postclose pt
use `t', clear
reshape wide value, i(ord variable level) j(col)
sort ord
drop ord
labs
local k = 0
forvalues r = 1/3 {
    forvalues m = 1/3 {
        local ++k
        label var value`k' "`: label lruca `r'', `: label lmcd `m''"
    }
}
export excel using "$v2/results/Table1.xlsx", replace firstrow(varlabels)

* Table 2. Unadjusted distance and transport interval by county access
use "$v2/work/analytic.dta", clear
postfile pt byte mcd str12 (n_pregnant n_comparison) str14 (miles_pregnant miles_comparison) str6 miles_difference ///
    str14 (minutes_pregnant minutes_comparison) str6 minutes_difference using `t', replace
forvalues m = 0/3 {
    local c = cond(`m' == 0, "1", "mcd3 == `m'")
    foreach y in miles t_transport {
        foreach g in 1 0 {
            quietly summarize `y' if `c' & treat == `g'
            local n`g' = string(r(N), "%12.0fc")
            local m`g' = r(mean)
            local s_`y'_`g' = string(r(mean), "%5.1f") + " (" + string(r(sd), "%5.1f") + ")"
        }
        local d_`y' = string(`m1' - `m0', "%5.1f")
    }
    post pt (`m') ("`n1'") ("`n0'") ("`s_miles_1'") ("`s_miles_0'") ("`d_miles'") ///
        ("`s_t_transport_1'") ("`s_t_transport_0'") ("`d_t_transport'")
}
postclose pt
use `t', clear
labs
label values mcd lmcd
decode mcd, gen(access)
replace access = "All transports" if mcd == 0
order access
drop mcd
export excel using "$v2/results/Table2.xlsx", replace firstrow(variables)

* Table 3 and eTable 3. Adjusted mean excess and mean ratios, main and joint models
use "$v2/work/models_excess.dta" if model != "saturated", clear
labs
label values ruca lruca
label values mcd lmcd
decode ruca, gen(rs)
decode mcd, gen(ms)
gen int ord = cond(ruca == 0, 10 + mcd, cond(mcd == 0, 20 + ruca, 30 + 3 * ruca + mcd))
replace ord = 0 if model == "main"
gen str70 group = "All transports"
replace group = "County access: " + ms if model == "joint" & ruca == 0
replace group = "Rurality: " + rs if model == "joint" & mcd == 0
replace group = rs + ", " + lower(ms) if ruca > 0 & mcd > 0
cistr excess exc exc_lo exc_hi %4.1f "-"
cistr mean_ratio ratio ratio_lo ratio_hi %4.2f "-"
gen str12 n_pregnant = string(n_preg, "%12.0fc")
gen str12 n_comparison = string(n_cmp, "%12.0fc")
gen str6 mean_pregnant = string(mean_preg, "%4.1f")
sort outcome ord
preserve
keep outcome group n_pregnant n_comparison mean_pregnant mean_ratio excess
export excel using "$v2/results/eTable3.xlsx", replace firstrow(variables)
restore
keep ord group outcome n_pregnant n_comparison excess
reshape wide excess, i(ord group n_pregnant n_comparison) j(outcome) string
sort ord
drop ord
export excel using "$v2/results/Table3.xlsx", replace firstrow(variables)

* Table 4. Delivery before hospital arrival by county access
use "$v2/work/analytic.dta" if treat == 1 & labor == 1 & mcd3 != 9, clear
postfile pt str8 outcome byte level str12 (transports deliveries) str24 per_1000 using `t', replace
foreach y in transit scene before {
    forvalues l = 1/3 {
        quietly count if mcd3 == `l'
        local n = r(N)
        quietly count if mcd3 == `l' & deliv_`y' == 1
        local k = r(N)
        quietly cii proportions `n' `k', exact
        post pt ("`y'") (`l') (string(`n', "%12.0fc")) (string(`k', "%12.0fc")) ///
            (string(1000 * r(proportion), "%4.1f") + " (" + string(1000 * r(lb), "%4.1f") + "-" + string(1000 * r(ub), "%4.1f") + ")")
    }
}
postclose pt
use "$v2/work/models_birth.dta" if model == "adjusted" & inlist(stat, "rr", "rd"), clear
gen str30 v = string(est, "%4.2f") + " (" + string(lo, "%4.2f") + "-" + string(hi, "%4.2f") + ")" if stat == "rr"
replace v = string(est, "%4.1f") + " (" + string(lo, "%4.1f") + " to " + string(hi, "%4.1f") + ")" if stat == "rd"
keep outcome level stat v
reshape wide v, i(outcome level) j(stat) string
merge 1:1 outcome level using `t', nogenerate
replace vrr = "1 [Reference]" if level == 1
replace vrd = "0 [Reference]" if level == 1
gen byte o = 1 * (outcome == "transit") + 2 * (outcome == "scene") + 3 * (outcome == "before")
gen str30 timing = cond(o == 1, "During transport", cond(o == 2, "On scene, before departure", "Before the ambulance arrived"))
labs
label values level lmcd
decode level, gen(access)
sort o level
keep timing access transports deliveries per_1000 vrr vrd
order timing access transports deliveries per_1000 vrr vrd
rename (vrr vrd) (adjusted_rr adjusted_rd_per_1000)
export excel using "$v2/results/Table4.xlsx", replace firstrow(variables)

* eTable 1. Selection of the study sample
use "$v2/work/flow.dta", clear
gen str12 n_pregnant = string(pregnant, "%12.0fc")
gen str12 n_comparison = string(comparison, "%12.0fc")
keep criterion n_pregnant n_comparison
export excel using "$v2/results/eTable1.xlsx", replace firstrow(variables)

* eTable 2. Characteristics of pregnant and comparison transports
use "$v2/work/analytic.dta", clear
postfile pt int ord str70 variable str40 level byte col str24 value using `t', replace
forvalues c = 1/2 {
    local cond "treat == `=2 - `c''"
    tabhead `c' "`cond'"
    tabcat `c' "`cond'" 10 "age_group race5 year ruca3 mcd4 svi_q_m region_n crew"
    local o = 2
    foreach v in age miles t_transport {
        local ++o
        if "`v'" == "miles" local o = 900
        local vl = cond("`v'" == "age", "Age, median (IQR), y", cond("`v'" == "miles", "Loaded distance, median (IQR), miles", "Transport interval, median (IQR), min"))
        local f = cond("`v'" == "age", "%2.0f", "%4.1f")
        quietly summarize `v' if `cond', detail
        post pt (`o') ("`vl'") ("") (`c') (string(r(p50), "`f'") + " (" + string(r(p25), "`f'") + "-" + string(r(p75), "`f'") + ")")
    }
}
postclose pt
use `t', clear
reshape wide value, i(ord variable level) j(col)
sort ord
drop ord
rename (value1 value2) (pregnant comparison)
export excel using "$v2/results/eTable2.xlsx", replace firstrow(variables)

* eTable 4. Adjusted mean excess by rurality and county access, joint and saturated models
use "$v2/work/models_excess.dta" if ruca > 0 & mcd > 0, clear
labs
label values ruca lruca
label values mcd lmcd
decode ruca, gen(rs)
decode mcd, gen(ms)
gen str70 group = rs + ", " + lower(ms)
cistr excess exc exc_lo exc_hi %4.1f "-"
keep outcome ruca mcd group model excess
reshape wide excess, i(outcome ruca mcd group) j(model) string
sort outcome ruca mcd
drop ruca mcd
export excel using "$v2/results/eTable4.xlsx", replace firstrow(variables)

* eTable 5. Tests of the product terms
use "$v2/work/models_tests.dta", clear
pstr p_value p
keep outcome test df p_value
export excel using "$v2/results/eTable5.xlsx", replace firstrow(variables)

* eTable 6. Delivery before hospital arrival: unadjusted and adjusted risk ratios, trend and adjusted risks
use "$v2/work/models_birth.dta" if stat != "rd", clear
gen str30 v = string(est, "%4.2f") + " (" + string(lo, "%4.2f") + "-" + string(hi, "%4.2f") + ")"
replace v = string(est, "%4.1f") + " (" + string(lo, "%4.1f") + "-" + string(hi, "%4.1f") + ")" if stat == "risk"
pstr pv p
keep outcome model stat level v pv
reshape wide v pv, i(outcome stat level) j(model) string
gen byte o = 1 * (outcome == "transit") + 2 * (outcome == "scene") + 3 * (outcome == "before")
gen byte so = 1 * (stat == "rr") + 2 * (stat == "trend") + 3 * (stat == "risk")
labs
label values level lmcd
decode level, gen(access)
gen str60 term = access + " vs full access" if stat == "rr"
replace term = "Per level of lower access (trend)" if stat == "trend"
replace term = "Adjusted risk per 1,000, " + lower(access) if stat == "risk"
sort o so level
keep outcome term vunadjusted vadjusted pvadjusted
order outcome term vunadjusted vadjusted pvadjusted
rename (vunadjusted vadjusted pvadjusted) (unadjusted adjusted p_adjusted)
export excel using "$v2/results/eTable6.xlsx", replace firstrow(variables)

* eTable 7. Transports excluded for missing or invalid outcome data and transports retained
use "$v2/work/excluded.dta", clear
gen byte col = 1 + excluded + 2 * (treat == 0)
postfile pt int ord str70 variable str40 level byte col str24 value using `t', replace
forvalues c = 1/4 {
    tabhead `c' "col == `c'"
    tabcat `c' "col == `c'" 10 "age_group race5 year ruca3m"
    if inlist(`c', 2, 4) {
        quietly count if col == `c'
        local N = r(N)
        local o = 900
        foreach v in bad_miles bad_time {
            local ++o
            local vl = cond("`v'" == "bad_miles", "Loaded distance missing or invalid", "Transport interval missing or invalid")
            quietly count if col == `c' & `v' == 1
            post pt (`o') ("Reason for exclusion, No. (%)") ("`vl'") (`c') (string(r(N), "%12.0fc") + " (" + string(100 * r(N) / `N', "%4.1f") + ")")
        }
    }
}
postclose pt
use `t', clear
reshape wide value, i(ord variable level) j(col)
sort ord
drop ord
rename (value1 value2 value3 value4) (pregnant_retained pregnant_excluded comparison_retained comparison_excluded)
export excel using "$v2/results/eTable7.xlsx", replace firstrow(variables)

* Counts quoted in the text
use "$v2/work/analytic.dta", clear
postfile pt str60 item double n using `t', replace
foreach c in "1" "treat == 1 & labor == 1 & mcd3 != 9" {
    foreach v in agency_n cell {
        quietly levelsof `v' if `c'
        post pt ("`v', `c'") (r(r))
    }
}
foreach y in transit scene before {
    quietly count if treat == 1 & labor == 1 & mcd3 != 9 & deliv_`y' == 1
    post pt ("deliv_`y', labor impression and county linked") (r(N))
}
postclose pt
use `t', clear
export excel using "$v2/results/Text_numbers.xlsx", replace firstrow(variables)

log close

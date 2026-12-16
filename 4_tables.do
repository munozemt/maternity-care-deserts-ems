* 4_tables.do
* Tables and figure of the manuscript and supplement, written to one Word document (results/Tables.docx).
* Part 1 builds the descriptive tables from the analytic sample; part 2 draws the figure; part 3 writes
* every table with putdocx from the result files of 1_sample.do, 2_analysis.do, and 3_robustness.do.

clear all
set more off
version 16
set varabbrev off

* Set v2 to the Desert/ folder of the project
global v2 "/path/to/project/Desert"
capture log close
log using "$v2/logs/4_tables.log", replace text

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

* Value labels for results files
program define labs
    label define lruca 1 "Urban" 2 "Large rural" 3 "Small or isolated rural", replace
    label define lmcd 1 "Full access" 2 "Moderate or low access" 3 "Maternity care desert", replace
end

tempfile t

* ---------------------------------------------------------------------------------------------
* Part 1. Descriptive tables built from the analytic sample
* ---------------------------------------------------------------------------------------------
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
save "$v2/work/tab_table1.dta", replace

* Table 2. Unadjusted distance and transport time by county access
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
save "$v2/work/tab_table2.dta", replace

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
        local vl = cond("`v'" == "age", "Age, median (IQR), y", cond("`v'" == "miles", "Transport distance, median (IQR), miles", "Transport time, median (IQR), min"))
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
save "$v2/work/tab_etable2.dta", replace

* eTable 3. Transports excluded for missing or invalid outcome data and transports retained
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
            local vl = cond("`v'" == "bad_miles", "Transport distance missing or invalid", "Transport time missing or invalid")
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
save "$v2/work/tab_etable3.dta", replace

* ---------------------------------------------------------------------------------------------
* Part 2. Figure
* ---------------------------------------------------------------------------------------------
* Figure: adjusted mean additional distance by county access within each rurality level (fully interacted model)
capture noisily {
    use "$v2/work/std_estimates.dta" if variant == "primary" & model == "saturated" & outcome == "miles" ///
        & substr(estimand, 1, 5) == "cell_", clear
    gen byte ruca = real(substr(estimand, 6, 1))
    gen byte mcd = real(substr(estimand, 8, 1))
    label define lr 1 "Urban" 2 "Large rural" 3 "Small or isolated rural"
    label define lm 1 "Full" 2 "Moderate or low" 3 "Desert"
    label values ruca lr
    label values mcd lm
    twoway (rcap lo hi mcd, lcolor(black)) (scatter est mcd, mcolor(black) msymbol(circle)), ///
        by(ruca, rows(1) legend(off) note("")) xlabel(1 2 3, valuelabel angle(30)) xscale(range(0.5 3.5)) ///
        ytitle("Adjusted mean additional distance, miles") xtitle("County maternity care access") ylabel(0(5)15)
    graph export "$v2/results/Figure_cells.png", replace width(2400)
    graph export "$v2/results/Figure_cells.pdf", replace
    graph close _all
}

* ---------------------------------------------------------------------------------------------
* Part 3. Word document with every table and the figure (results/Tables.docx), written with putdocx
* from the result files of 2_analysis.do and 3_robustness.do
* ---------------------------------------------------------------------------------------------
global ACC `"cond(mcd == 1, "Full access", cond(mcd == 2, "Moderate or low access", cond(mcd == 3, "Maternity care desert", "All transports")))"'
global RUC `"cond(ruca == 1, "Urban", cond(ruca == 2, "Large rural", "Small or isolated rural"))"'

* Formatted strings: estimate (95% CI), count, and P value
program define mkci
    args nv e l h d
    gen str40 `nv' = strtrim(string(`e', "%12.`d'f")) + " (" + strtrim(string(`l', "%12.`d'f")) + " to " ///
        + strtrim(string(`h', "%12.`d'f")) + ")" if !missing(`e')
end
program define mkn
    args nv x
    gen str14 `nv' = strtrim(string(`x', "%14.0fc")) if !missing(`x')
end
program define mkp
    args nv p
    gen str8 `nv' = cond(missing(`p'), "", cond(`p' < 0.001, "<.001", cond(`p' > 0.99, ">.99", ///
        cond(`p' < 0.01, substr(string(`p', "%5.3f"), 2, .), substr(string(`p', "%4.2f"), 2, .)))))
end
* Section row (text in the first column, bold) at position o
program define addsec
    args o text
    local n = _N + 1
    set obs `n'
    replace o = `o' in `n'
    replace c1 = "`text'" in `n'
    replace sec = 1 in `n'
end
* Header row added as the first row
program define addhead
    local n = _N + 1
    set obs `n'
    replace o = -1 in `n'
    local j = 0
    foreach h of local 0 {
        local ++j
        replace c`j' = `"`h'"' in `n'
    }
    sort o, stable
end
* Writes the data in memory (columns c1, c2, ...; sec marks section rows) as a table
program define wtab
    syntax, Title(string) [Note(string) Fsize(real 9) NEWpage]
    if "`newpage'" != "" putdocx pagebreak
    putdocx paragraph
    putdocx text (`"`title'"'), bold
    local v ""
    forvalues j = 1/30 {
        capture confirm variable c`j'
        if !_rc local v "`v' c`j'"
    }
    putdocx table tb = data("`v'"), border(all, nil) layout(autofitcontents)
    putdocx table tb(.,.), font("Times New Roman", `fsize')
    putdocx table tb(1,.), bold border(top, single) border(bottom, single)
    local n = _N
    putdocx table tb(`n',.), border(bottom, single)
    local k : word count `v'
    forvalues i = 2/`n' {
        if sec[`i'] == 1 putdocx table tb(`i',1), colspan(`k') bold
    }
    if `"`note'"' != "" {
        putdocx paragraph
        putdocx text (`"`note'"'), font("Times New Roman", 8)
    }
end

putdocx clear
putdocx begin, pagesize(letter) landscape font("Times New Roman", 9)

* Table 1
use "$v2/work/tab_table1.dta", clear
gen double o = _n
rename (variable level) (c1 c2)
forvalues k = 1/9 {
    local h`k' : variable label value`k'
    rename value`k' c`=`k' + 2'
}
gen byte rep = c1 == c1[_n - 1]
replace c1 = "" if rep
drop rep
gen byte sec = 0
addhead "Characteristic" " " "`h1'" "`h2'" "`h3'" "`h4'" "`h5'" "`h6'" "`h7'" "`h8'" "`h9'"
wtab, title("Table 1. Characteristics of EMS Transports of Pregnant Patients by Rurality and County-Level Maternity Care Access") ///
    note("Columns are rurality of the scene and county maternity care access (March of Dimes). SVI indicates Social Vulnerability Index of the scene census tract.") fsize(7)

* Table 2
use "$v2/work/tab_table2.dta", clear
gen double o = _n
local j = 0
foreach v in access n_pregnant n_comparison miles_pregnant miles_comparison miles_difference minutes_pregnant minutes_comparison minutes_difference {
    local ++j
    rename `v' c`j'
}
gen byte sec = 0
addhead "County access" "Pregnant, No." "Comparison, No." "Distance, pregnant, mean (SD), miles" "Distance, comparison, mean (SD), miles" ///
    "Difference, miles" "Time, pregnant, mean (SD), min" "Time, comparison, mean (SD), min" "Difference, min"
wtab, title("Table 2. Unadjusted Transport Distance and Time by County-Level Maternity Care Access") newpage ///
    note("Differences are unadjusted (pregnant minus comparison) and are computed from unrounded means.")

* Table 3
use "$v2/work/additions.dta" if block == "ols_nf", clear
gen str18 estimand = "d_nonfull_full"
replace model = "ols"
keep outcome model estimand est lo hi
tempfile nf
save `nf'
use "$v2/work/std_tests.dta", clear
foreach oc in miles minutes {
    quietly summarize p if outcome == "`oc'" & test == "three-way term"
    local p_`oc'_ppm = substr(string(r(mean), "%4.2f"), 2, .)
    quietly summarize p if outcome == "`oc'" & test == "ols three-way term"
    local p_`oc'_ols = substr(string(r(mean), "%4.2f"), 2, .)
}
use "$v2/work/std_estimates.dta", clear
quietly summarize n_preg if estimand == "overall" & model == "single" & outcome == "miles"
local NP = strtrim(string(r(mean), "%9.0fc"))
quietly summarize n_cmp if estimand == "overall" & model == "single" & outcome == "miles"
local NC = strtrim(string(r(mean), "%9.0fc"))
keep if inlist(estimand, "overall", "std_full", "std_modlow", "std_desert", "std_nonfull", "d_modlow_full", "d_desert_full", "d_desert_modlow", "d_nonfull_full")
append using `nf'
mkci ci est lo hi 2
gen str12 col = outcome + "_" + cond(model == "ols", "ols", "ppm")
keep estimand col ci
reshape wide ci, i(estimand) j(col) string
gen double o = 1 * (estimand == "overall") + 3 * (estimand == "std_full") + 4 * (estimand == "std_modlow") + 5 * (estimand == "std_desert") ///
    + 6 * (estimand == "std_nonfull") + 8 * (estimand == "d_modlow_full") + 9 * (estimand == "d_desert_full") ///
    + 10 * (estimand == "d_desert_modlow") + 11 * (estimand == "d_nonfull_full")
gen str60 c1 = cond(o == 1, "All transports", cond(o == 3, "   Full access", cond(o == 4, "   Moderate or low access", ///
    cond(o == 5, "   Maternity care desert", cond(o == 6, "   Not full access (moderate, low, or desert)", cond(o == 8, "   Moderate or low minus full", ///
    cond(o == 9, "   Desert minus full", cond(o == 10, "   Desert minus moderate or low", "   Not full minus full"))))))))
rename (cimiles_ppm cimiles_ols ciminutes_ppm ciminutes_ols) (c2 c3 c4 c5)
gen byte sec = 0
addsec 2 "Standardized to a common rurality distribution"
addsec 7 "Contrasts, standardized"
addhead " " "Distance, miles (95% CI), Poisson" "Distance, miles (95% CI), linear" "Time, minutes (95% CI), Poisson" "Time, minutes (95% CI), linear"
wtab, title("Table 3. Adjusted Mean Additional Transport Distance and Time of Pregnant Patients, Overall and by County Maternity Care Access Standardized for Rurality") newpage ///
    note("Poisson pseudo-maximum likelihood and linear models with agency x rurality x year strata, adjusted for age group, race and ethnicity, SVI quartile, and county access; standard errors clustered by agency. Access-specific estimates come from the fully interacted model (pregnant x rurality x access) and are standardized to the rurality distribution of all transports of pregnant patients with a linked county. 95% CIs of the Poisson estimates by the delta method. Test of the three-way term, Poisson P = `p_miles_ppm' (distance) and `p_minutes_ppm' (time); linear P = `p_miles_ols' and `p_minutes_ols'. N = `NP' pregnant and `NC' comparison transports.")

* Figure
putdocx pagebreak
putdocx paragraph
putdocx text ("Figure. Adjusted Mean Additional Transport Distance by County Maternity Care Access Within Each Rurality Level"), bold
putdocx paragraph
putdocx image "$v2/results/Figure_cells.png", width(6.5)
putdocx paragraph
putdocx text ("Points are estimates from the fully interacted model and bars are 95% CIs."), font("Times New Roman", 8)

* Table 4
use "$v2/work/deliv_models.dta" if inlist(stat, "rr", "rd", "rr_nf", "rr_3v2"), clear
drop if stat == "rd" & model == "minimal"
gen byte row = cond(inlist(stat, "rr", "rd"), level, cond(stat == "rr_nf", 4, 5))
mkci a est lo hi 2
mkci b est lo hi 1
gen str40 ci = cond(stat == "rd", b, a)
gen str12 col = cond(stat == "rd", "rd", "rr") + "_" + model
keep outcome row col ci
reshape wide ci, i(outcome row) j(col) string
tempfile dmod
save `dmod'
use "$v2/work/deliv_counts.dta" if mcd > 0, clear
gen byte row = mcd
merge 1:1 outcome row using `dmod', nogenerate
gen str40 c2 = strtrim(string(events, "%9.0fc")) + "/" + strtrim(string(n, "%9.0fc")) if row <= 3
gen str10 c3 = strtrim(string(risk1000, "%9.1f")) if row <= 3
mkn c4 n_agencies_events
gen str40 c5 = cond(row == 1, "1 [Reference]", cirr_minimal)
gen str40 c6 = cond(row == 1, "1 [Reference]", cirr_full)
gen str40 c7 = cond(row == 1, "0 [Reference]", cird_full)
gen byte oo = 1 * (outcome == "transit") + 2 * (outcome == "transit_ar") + 3 * (outcome == "any") + 4 * (outcome == "scene") + 5 * (outcome == "before")
gen double o = oo * 10 + row
replace mcd = row if missing(mcd)
gen str60 c1 = "   " + cond(row <= 3, $ACC, cond(row == 4, "Not full vs full access", "Desert vs moderate or low"))
gen byte sec = 0
addsec 10 "During transport"
addsec 20 "During transport, at-risk denominator"
addsec 30 "Any EMS-attended delivery (on scene or during transport)"
addsec 40 "On scene, before departure"
addsec 50 "Before the ambulance arrived"
addhead "Timing of delivery and county access" "Deliveries/transports" "Per 1000" "Agencies with events, No." ///
    "Risk ratio (95% CI), adjusted for age and year" "Risk ratio (95% CI), fully adjusted" "Risk difference per 1000 (95% CI), fully adjusted"
wtab, title("Table 4. Deliveries Among Transports of Pregnant Patients With a Labor Impression, by County Maternity Care Access") newpage ///
    note("Poisson regression with robust variance clustered by agency. Fully adjusted models add rurality, race and ethnicity, and SVI quartile. Risk differences by marginal standardization. The at-risk denominator excludes patients who delivered before the ambulance arrived or on scene. Delivery before the ambulance arrived is a negative control outcome.")

* eTable 1
use "$v2/work/flow.dta", clear
gen double o = step
gen str120 c1 = criterion
mkn c2 pregnant
mkn c3 comparison
gen byte sec = 0
addhead "Criterion" "Pregnant, No." "Comparison, No."
wtab, title("eTable 1. Selection of the Analytic Sample") newpage

* eTable 2
use "$v2/work/tab_etable2.dta", clear
gen double o = _n
rename (variable level pregnant comparison) (c1 c2 c3 c4)
gen byte rep = c1 == c1[_n - 1]
replace c1 = "" if rep
drop rep
gen byte sec = 0
addhead "Characteristic" " " "Pregnant" "Comparison"
wtab, title("eTable 2. Characteristics of Pregnant and Comparison Transports") newpage fsize(8) ///
    note("SVI indicates Social Vulnerability Index of the scene census tract.")

* eTable 3
use "$v2/work/tab_etable3.dta", clear
gen double o = _n
rename (variable level pregnant_retained pregnant_excluded comparison_retained comparison_excluded) (c1 c2 c3 c4 c5 c6)
gen byte rep = c1 == c1[_n - 1]
replace c1 = "" if rep
drop rep
gen byte sec = 0
addhead "Characteristic" " " "Pregnant, retained" "Pregnant, excluded" "Comparison, retained" "Comparison, excluded"
wtab, title("eTable 3. Transports Excluded for Missing or Invalid Outcome Data and Transports Retained") newpage fsize(8) ///
    note("Transports of patients that met all other inclusion criteria. Excluded transports had a missing or invalid transport distance (outside 0 to 300 miles) or transport time (outside 0 to 180 minutes).")

* eTable 4A
use "$v2/work/std_estimates.dta" if substr(estimand, 1, 5) == "cell_" & model == "saturated", clear
gen byte ruca = real(substr(estimand, 6, 1))
gen byte mcd = real(substr(estimand, 8, 1))
mkci ci est lo hi 2
keep outcome ruca mcd ci
reshape wide ci, i(ruca mcd) j(outcome) string
merge 1:1 ruca mcd using "$v2/work/robust_agencies.dta", keep(match) nogenerate
gen double o = ruca * 10 + mcd
gen str60 c1 = "   " + $ACC
mkn c2 n_agencies
mkn c3 n_pregnant
mkn c4 n_comparison
rename (cimiles ciminutes) (c5 c6)
gen byte sec = 0
addsec 10 "Urban"
addsec 20 "Large rural"
addsec 30 "Small or isolated rural"
addhead "Rurality and county access" "Agencies, No." "Pregnant, No." "Comparison, No." "Additional distance, miles (95% CI)" "Additional time, minutes (95% CI)"
wtab, title("eTable 4A. Adjusted Mean Additional Transport Distance and Time by Rurality and County Maternity Care Access, Fully Interacted Model") newpage ///
    note("Agencies with transports of pregnant patients in the cell. County identifiers are not in the ESO research data.")

* eTable 4B
use "$v2/work/within_rurality.dta", clear
mkci ci est lo hi 2
gen str16 col = outcome + "_" + model
keep ruca contrast col ci p
reshape wide ci p, i(ruca contrast) j(col) string
gen byte k = 1 * (contrast == "modlow_full") + 2 * (contrast == "desert_full") + 3 * (contrast == "desert_modlow")
gen double o = ruca * 10 + k
gen str60 c1 = "   " + cond(k == 1, "Moderate or low minus full", cond(k == 2, "Desert minus full", "Desert minus moderate or low"))
rename (cimiles_poisson cimiles_ols) (c2 c3)
mkp c4 pmiles_poisson
rename (ciminutes_poisson ciminutes_ols) (c5 c6)
mkp c7 pminutes_poisson
gen byte sec = 0
addsec 10 "Urban"
addsec 20 "Large rural"
addsec 30 "Small or isolated rural"
addhead "Rurality and contrast" "Miles, Poisson" "Miles, linear" "P (Poisson)" "Minutes, Poisson" "Minutes, linear" "P (Poisson)"
wtab, title("eTable 4B. Access Contrasts in Additional Distance and Time Within Each Rurality Level, Fully Interacted Model") ///
    note("Estimates (95% CI). Standard errors clustered by agency.")

* eTable 5
use outcome model estimand est lo hi using "$v2/work/std_estimates.dta" if model == "ols", clear
tempfile b1 ols
save `ols'
use "$v2/work/std_tests.dta" if strpos(test, "wild boot") > 0, clear
gen str18 estimand = cond(strpos(test, "m2") > 0, "d_modlow_full", "d_desert_full")
rename (stat df) (blo bhi)
keep outcome estimand blo bhi p
merge 1:1 outcome estimand using `ols', keep(match) nogenerate
gen double o = 10 + 2 * (outcome == "minutes") + (estimand == "d_desert_full")
gen str60 c1 = "   " + cond(estimand == "d_modlow_full", "Moderate or low minus full", "Desert minus full") + ", " + outcome
keep o c1 est lo hi blo bhi p
save `b1'
use "$v2/work/division_boot.dta" if inlist(method, "cluster div", "wild webb"), clear
gen str1 m = cond(method == "cluster div", "c", "w")
keep outcome contrast m est lo hi p
reshape wide est lo hi p, i(outcome contrast) j(m) string
gen byte k = 1 * (contrast == "overall") + 2 * (contrast == "modlow_full") + 3 * (contrast == "desert_full") + 4 * (contrast == "desert_modlow")
gen double o = 30 + 10 * (outcome == "minutes") + k
gen str60 c1 = "   " + cond(k == 1, "All transports", cond(k == 2, "Moderate or low minus full", cond(k == 3, "Desert minus full", "Desert minus moderate or low"))) + ", " + outcome
rename (estc loc hic low hiw pw) (est lo hi blo bhi p)
keep o c1 est lo hi blo bhi p
append using `b1'
gen str12 c2 = strtrim(string(est, "%9.2f"))
gen str30 c3 = strtrim(string(lo, "%9.2f")) + " to " + strtrim(string(hi, "%9.2f"))
gen str30 c4 = strtrim(string(blo, "%9.2f")) + " to " + strtrim(string(bhi, "%9.2f"))
replace c3 = "" if o >= 30
mkp c5 p
gen byte sec = 0
addsec 9 "Wild cluster bootstrap by agency, linear model (999 replications)"
addsec 29 "Clustering by census division (9 clusters), linear model, wild cluster bootstrap with Webb weights (9999 replications)"
addhead "Contrast and outcome" "Estimate" "95% CI, clustered by agency" "95% CI, wild bootstrap" "P, wild bootstrap"
wtab, title("eTable 5. Inference for the Rurality-Standardized Access Contrasts: Wild Cluster Bootstrap by Agency and Clustering by Census Division") newpage ///
    note("With 9 census divisions, cluster-robust intervals are unreliable and are not shown; inference in the second block relies on the wild cluster bootstrap. County identifiers are not in the ESO research data. Agencies with transports in more than one division were assigned to the division with most of their transports.")

* eTable 6
use "$v2/work/robust_notes.dta", clear
local bigall = strtrim(string(v1[2], "%9.0fc"))
local bigpreg = strtrim(string(v1[3], "%9.0fc"))
use "$v2/work/robust_estimates.dta", clear
append using "$v2/work/std_estimates.dta"
keep if model != "ols" & inlist(estimand, "overall", "d_nonfull_full", "d_desert_modlow")
drop if outcome == "minutes" & estimand == "d_desert_modlow"
mkci ci est lo hi 2
gen str8 col = cond(outcome == "miles", "mi", "mn") + cond(estimand == "overall", "_all", cond(estimand == "d_nonfull_full", "_nf", "_dm"))
gen double np = n_preg if col == "mi_all"
gen double nc = n_cmp if col == "mi_all"
bysort variant (np): replace np = np[1]
bysort variant (nc): replace nc = nc[1]
keep variant col ci np nc
reshape wide ci, i(variant) j(col) string
local k = 0
gen double o = .
gen str80 c1 = ""
foreach x in "primary|Primary analysis" "norace|Without adjustment for race and ethnicity" "nobig10|Without the 10 largest agencies" ///
    "trim1|Top 1% of the outcome removed within each cell" "nozero|Records with a value of 0 removed" "age18|Age 18 to 44 y" ///
    "nopsych|Comparison without behavioral health transports" "loosecmp|Comparison not requiring the pregnancy field documented as no" ///
    "subtype1|   Labor impression" "subtype2|   Other obstetric emergency" "subtype3|   Pregnancy over 20 wk, other impression" {
    local ++k
    local v = substr("`x'", 1, strpos("`x'", "|") - 1)
    local l = substr("`x'", strpos("`x'", "|") + 1, .)
    replace o = `k' if variant == "`v'"
    replace c1 = "`l'" if variant == "`v'"
}
mkn c2 np
mkn c3 nc
rename (cimi_all cimi_nf cimi_dm cimn_all cimn_nf) (c4 c5 c6 c7 c8)
gen byte sec = 0
addsec 8.5 "Type of pregnant transport"
addhead "Analysis" "Pregnant, No." "Comparison, No." "Miles, all transports" "Miles, not full minus full" "Miles, desert minus moderate or low" ///
    "Minutes, all transports" "Minutes, not full minus full"
wtab, title("eTable 6. Sensitivity Analyses of the Additional Distance and Time") newpage fsize(8) ///
    note("Estimates (95% CI). Contrasts are standardized for rurality. The top 1% was removed within each combination of rurality, county access, and group. Each analysis keeps only agency x rurality x year strata with transports of both groups, so restricting one group can also change the number of transports of the other. The 10 largest agencies contributed `bigall' transports, `bigpreg' of pregnant patients. Other obstetric emergency includes pre-eclampsia, postpartum hemorrhage, and retained placenta; obstetric conditions before 20 weeks are not part of the pregnant group.")

* eTable 7
use "$v2/work/robust_distribution.dta", clear
gen double o = 100 * (outcome == "minutes") + 10 * mcd + (1 - treat) + 1
gen str60 c1 = "   " + $ACC + cond(treat == 1, ", pregnant", ", comparison")
mkn c2 n
local j = 2
foreach v in mean p25 p50 p75 p90 p99 {
    local ++j
    gen str10 c`j' = strtrim(string(`v', "%9.1f"))
}
mkn c9 n_zero
gen str10 c10 = strtrim(string(pct_integer, "%9.1f"))
gen str10 c11 = strtrim(string(pct_mult5, "%9.1f"))
gen byte sec = 0
addsec 0 "Transport distance, miles"
addsec 100 "Transport time, minutes"
addhead "Outcome, county access, and group" "No." "Mean" "P25" "Median" "P75" "P90" "P99" "Value of 0, No." "Whole number, %" "Multiple of 5, %"
wtab, title("eTable 7. Distribution of Transport Distance and Time, Records With a Value of 0, and Heaping") newpage fsize(8)

* eTable 8
use "$v2/work/additions.dta" if block == "within", clear
mkci ci est lo hi 2
gen str4 t = cond(term == "t_m2", "a2", cond(term == "t_m3", "a3", "a32"))
keep outcome model t ci
reshape wide ci, i(outcome model) j(t) string
tempfile addw
save `addw'
use "$v2/work/robust_notes.dta", clear
local nag = strtrim(string(v1[4], "%9.0fc"))
local nmulti = strtrim(string(v2[4], "%9.0fc"))
use "$v2/work/robust_within.dta", clear
mkci ci ratio lo hi 2
gen str4 t = cond(term == "t_m2", "r2", "r3")
keep outcome model t ci n_preg
reshape wide ci, i(outcome model) j(t) string
merge 1:1 outcome model using `addw', nogenerate
gen byte k = 1 * (model == "all") + 2 * (model == "multi") + 3 * (model == "multi_agencyfe")
gen double o = 10 * (outcome == "minutes") + k
gen str70 c1 = "   " + cond(k == 1, "All agencies", cond(k == 2, "Agencies in more than 1 access category", "Same agencies, with agency x pregnant effects"))
mkn c2 n_preg
rename (cir2 cir3 cia2 cia3 cia32) (c3 c4 c5 c6 c7)
gen byte sec = 0
addsec 0 "Miles"
addsec 10 "Minutes"
addhead "Outcome and model" "Pregnant, No." "Ratio of ratios, moderate or low vs full" "Ratio of ratios, desert vs full" ///
    "Additive, moderate or low minus full" "Additive, desert minus full" "Additive, desert minus moderate or low"
wtab, title("eTable 8. Access Contrasts in Agencies With Transports of Pregnant Patients in More Than One Access Category") newpage fsize(8) ///
    note("`nmulti' of `nag' agencies had transports of pregnant patients in more than one access category. Ratio of ratios from Poisson models and additive contrasts from linear models, with pregnant x rurality and pregnant x access terms (not standardized), agency x rurality x year strata, clustered by agency. Agency x pregnant effects absorb the agency-specific difference between pregnant and comparison transports, so the access terms are identified only by variation within agencies.")

* eTable 9
use "$v2/work/robust_agencychar.dta", clear
mkci ci est lo hi 2
gen str4 t = cond(contrast == "modlow_full", "a", cond(contrast == "desert_full", "b", "c"))
keep outcome model t ci
reshape wide ci, i(outcome model) j(t) string
gen byte k = 1 * (model == "base") + 2 * (model == "division") + 3 * (model == "agency") + 4 * (model == "both")
gen double o = 10 * (outcome == "minutes") + k
gen str80 c1 = "   " + cond(k == 1, "Fully interacted linear model", cond(k == 2, "Plus pregnant x census division", ///
    cond(k == 3, "Plus pregnant x agency type, staffing, and level of service", "Plus both")))
rename (cia cib cic) (c2 c3 c4)
gen byte sec = 0
addsec 0 "Miles"
addsec 10 "Minutes"
addhead "Outcome and model" "Moderate or low minus full" "Desert minus full" "Desert minus moderate or low"
wtab, title("eTable 9. Rurality-Standardized Access Contrasts Allowing the Pregnant Indicator to Vary by Census Division and Agency Characteristics") ///
    note("Linear models with agency x rurality x year strata, clustered by agency. Agency type: fire department; community, nonprofit; governmental, nonfire; private, nonhospital; hospital; other. Staffing: nonvolunteer, mixed, volunteer. Level of service: paramedic or other. State identifiers are not in the ESO research data.")

* eTable 10
use "$v2/work/robust_svi.dta", clear
gen str20 ms = strtrim(string(mean, "%9.2f")) + " (" + strtrim(string(sd, "%9.2f")) + ")"
gen str10 q4 = strtrim(string(pct_q4, "%9.1f"))
gen str10 q34 = strtrim(string(pct_q34, "%9.1f"))
keep ruca mcd treat ms q4 q34
reshape wide ms q4 q34, i(ruca mcd) j(treat)
gen double o = ruca * 10 + mcd
gen str60 c1 = "   " + $ACC
rename (ms1 ms0 q41 q40 q341 q340) (c2 c3 c4 c5 c6 c7)
gen byte sec = 0
addsec 10 "Urban"
addsec 20 "Large rural"
addsec 30 "Small or isolated rural"
addhead "Rurality and county access" "Percentile, mean (SD), pregnant" "Percentile, mean (SD), comparison" "Most vulnerable quartile, %, pregnant" ///
    "Most vulnerable quartile, %, comparison" "More vulnerable half, %, pregnant" "More vulnerable half, %, comparison"
wtab, title("eTable 10. Overall Social Vulnerability Index of the Scene Census Tract in Pregnant and Comparison Transports, by Rurality and County Access") newpage ///
    note("Overall SVI (all 4 themes), national percentile ranking. Transports with a linked census tract.")

* eTable 11
use "$v2/work/response_times.dta", clear
gen byte k = 1 * (group == "pregnant") + 2 * (group == "labor") + 3 * (group == "comparison")
gen double o = k * 10 + mcd
gen str60 c1 = "   " + $ACC
mkn c2 n
local j = 2
foreach v in mean p25 p50 p75 p90 {
    local ++j
    gen str10 c`j' = strtrim(string(`v', "%9.1f"))
}
gen byte sec = 0
addsec 10 "Pregnant, all"
addsec 20 "Pregnant, labor impression"
addsec 30 "Comparison"
addhead "Group and county access" "No." "Mean" "P25" "Median" "P75" "P90"
wtab, title("eTable 11. Response Time (Dispatch to Arrival on Scene) by County Access, Minutes") note("Times of 0 to 120 minutes.")

* eTable 12
use "$v2/work/additions.dta" if inlist(block, "deliv_abs", "deliv_sens"), clear
tempfile addd
save `addd'
use "$v2/work/delivery_checks.dta", clear
quietly summarize p if check == "rurality" & model == "interaction"
local pint = substr(string(r(mean), "%4.2f"), 2, .)
quietly summarize p if check == "division" & model == "score_boot_webb"
local pdiv = substr(string(r(mean), "%5.3f"), 2, .)
mkci ci est lo hi 2
gen str40 c2 = ""
gen str20 c3 = ""
gen str60 c4 = ""
gen str90 c1 = ""
gen double o = .
* Dose-response rows: crude counts with the adjusted risk ratio of the same level
foreach v in dcat tcat {
    local base = cond("`v'" == "dcat", 10, 20)
    forvalues l = 0/4 {
        quietly levelsof ci if check == "dose_`v'" & model == "adj_rr" & level == "`l'", local(rr) clean
        replace c4 = cond(`l' == 0, "1 [Reference]", "`rr'") if check == "dose_`v'" & model == "crude" & level == "`l'"
        replace o = `base' + `l' + 1 if check == "dose_`v'" & model == "crude" & level == "`l'"
    }
}
replace c2 = strtrim(string(events, "%9.0fc")) + "/" + strtrim(string(n, "%9.0fc")) if model == "crude"
replace c3 = strtrim(string(est, "%9.1f")) if model == "crude"
local i = 0
foreach l in "Less than 5" "5 to less than 10" "10 to less than 20" "20 to less than 30" "30 or more" {
    local ++i
    replace c1 = "   `l'" if o == 10 + `i'
}
local i = 0
foreach l in "Less than 10" "10 to less than 20" "20 to less than 30" "30 to less than 45" "45 or more" {
    local ++i
    replace c1 = "   `l'" if o == 20 + `i'
}
replace o = 31 if model == "per10miles"
replace o = 32 if model == "per10mi_adjacc"
replace o = 33 if model == "nonfull_adjmi"
replace c1 = "Per 10 additional miles" if o == 31
replace c1 = "Per 10 additional miles, adjusted for access and rurality" if o == 32
replace c1 = "Not full vs full access, adjusted for distance" if o == 33
replace c4 = ci if inrange(o, 31, 33)
forvalues r = 1/3 {
    foreach f in 0 1 {
        quietly summarize events if check == "rurality" & level == "r`r'_nf`f'"
        local e`f' : display %9.0fc r(mean)
        quietly summarize n if check == "rurality" & level == "r`r'_nf`f'"
        local n`f' : display %9.0fc r(mean)
        quietly summarize est if check == "rurality" & level == "r`r'_nf`f'"
        local k`f' : display %4.1f r(mean)
    }
    replace o = 40 + `r' if check == "rurality" & model == "adj_rr" & level == "r`r'"
    replace c2 = strtrim("`e1'") + "/" + strtrim("`n1'") + " vs " + strtrim("`e0'") + "/" + strtrim("`n0'") if o == 40 + `r'
    replace c3 = strtrim("`k1'") + " vs " + strtrim("`k0'") if o == 40 + `r'
    replace c1 = "   " + cond(`r' == 1, "Urban", cond(`r' == 2, "Large rural", "Small or isolated rural")) if o == 40 + `r'
}
replace c4 = ci if inrange(o, 41, 43)
replace o = 51 if check == "nobig10"
replace c1 = "   Without the 10 largest agencies" if o == 51
replace c2 = strtrim(string(events, "%9.0fc")) + "/" + strtrim(string(n, "%9.0fc")) if o == 51
replace c4 = ci if o == 51
replace o = 53 if check == "division" & model == "div_cluster"
replace c1 = "   Clustered by census division (9 clusters)" if o == 53
replace c4 = ci + "; bootstrap P = `pdiv'" if o == 53
keep if !missing(o)
keep o c1 c2 c3 c4
append using `addd'
mkci cx est lo hi 2
mkci cn est lo hi 0
replace o = 52 if block == "deliv_sens" & outcome == "transit" & model == "labor_ext"
replace c1 = "   Denominator extended to any pregnant patient with an EMS-attended delivery" if o == 52
replace c2 = strtrim(string(n2, "%9.0fc")) + "/" + strtrim(string(n1, "%9.0fc")) if o == 52
replace c4 = cx if o == 52
foreach y in transit any {
    local oy = cond("`y'" == "transit", 61, 62)
    quietly levelsof cn if block == "deliv_abs" & outcome == "`y'" & term == "additional, mcd 2", local(a2) clean
    quietly levelsof cn if block == "deliv_abs" & outcome == "`y'" & term == "additional, mcd 3", local(a3) clean
    replace o = `oy' if block == "deliv_abs" & outcome == "`y'" & term == "additional, nonfull"
    replace c1 = "   " + cond("`y'" == "transit", "During transport", "Any EMS-attended delivery") if o == `oy'
    replace c2 = "Moderate or low, `a2'" if o == `oy'
    replace c3 = "Desert, `a3'" if o == `oy'
    replace c4 = "Not full access, " + cn if o == `oy'
}
keep if !missing(o)
keep o c1 c2 c3 c4
gen byte sec = 0
addsec 10 "Transport distance, miles"
addsec 20 "Transport time, minutes"
addsec 40 "Not full vs full access, by rurality"
addsec 50 "Not full vs full access, other checks"
addsec 60 "Additional deliveries over 2 years, fully adjusted, No. (95% CI)"
addhead " " "Deliveries/transports" "Per 1000" "Adjusted risk ratio (95% CI)"
wtab, title("eTable 12. Additional Analyses of Delivery During Transport Among Patients With a Labor Impression") newpage ///
    note("Poisson regression with robust variance clustered by agency. Dose-response models adjusted for age group, year, race and ethnicity, and SVI quartile; other models fully adjusted. Test of heterogeneity of the access association by rurality, P = `pint'. Transport time can be lengthened by a delivery during transport, so distance is the preferred exposure.")

* eTable 13
use "$v2/work/robust_hours.dta" if mcd != 9, clear
gen byte k = 1 * (item == "total_hours_by_access") + 2 * (item == "add_hours_agency_year") + 3 * (item == "pct_of_agency_minutes") + 4 * (item == "pooled_pct")
keep mcd k v1 v2 v3 v4
reshape wide v1 v2 v3 v4, i(mcd) j(k)
expand 2
bysort mcd: gen byte part = _n
gen double o = part * 10 + mcd
gen str60 c1 = "   " + $ACC
gen str30 c2 = cond(part == 1, strtrim(string(v21, "%9.0fc")), strtrim(string(v12, "%9.0fc")) + " agency-years")
gen str20 c3 = strtrim(string(v11, "%9.0fc")) if part == 1
gen str20 c4 = strtrim(string(v31, "%9.0fc")) if part == 1
gen str20 c5 = strtrim(string(100 * v11 / v31, "%9.1f")) if part == 1
gen str40 c6 = strtrim(string(v22, "%9.1f")) + " (" + strtrim(string(v32, "%9.1f")) + ", " + strtrim(string(v42, "%9.1f")) + ")" if part == 2
gen str40 c7 = strtrim(string(v23, "%9.2f")) + " (" + strtrim(string(v33, "%9.2f")) + ", " + strtrim(string(v43, "%9.2f")) + ")" if part == 2
gen str20 c8 = strtrim(string(v14, "%9.2f")) if part == 2
keep o c1-c8
gen byte sec = 0
addsec 10 "By county access of the transport, 2 years"
addsec 20 "By agency-year, classified by the access category of most of its transports of pregnant patients"
addhead " " "No." "Additional hours" "Transport hours of pregnant patients" "Additional, %" "Additional hours per agency-year, median (P75, P90)" ///
    "% of all agency transport time, median (P75, P90)" "Pooled %"
wtab, title("eTable 13. Additional Transport Hours of Pregnant Patients Relative to Transport Hours") fsize(8) ///
    note("Additional minutes are the individual differences from the fully interacted model. Agency transport time includes all emergency ground transports of the agency in the year. One-way transport interval only; return to service is not included.")

* eTable 14A
use "$v2/work/dest_props.dta" if ruca == 0 & mcd != 9 & inlist(item, "dest4", "cl_only_rec", "cl_any_rec", "patient", "protocol", "special", "physic", "family"), clear
gen str10 pc = strtrim(string(cond(item == "dest4", 100 - pct, pct), "%9.1f"))
keep group item mcd pc
reshape wide pc, i(group item) j(mcd)
gen byte k = 1 * (item == "cl_only_rec") + 2 * (item == "cl_any_rec") + 3 * (item == "patient") + 4 * (item == "protocol") + 5 * (item == "special") ///
    + 6 * (item == "physic") + 7 * (item == "family")
gen double o = 10 * (1 + (group == "comparison")) + k + 1
gen str70 c1 = "   " + cond(k == 0, "Any reason recorded, % of all transports", cond(k == 1, "Closest facility only", cond(k == 2, "Closest facility, alone or with another reason", cond(k == 3, "Patient's choice", ///
    cond(k == 4, "Protocol", cond(k == 5, "Regional specialty center", cond(k == 6, "Patient's physician's choice", "Family choice")))))))
rename (pc0 pc1 pc2 pc3) (c2 c3 c4 c5)
gen byte sec = 0
addsec 10 "Pregnant"
addsec 20 "Comparison"
addhead "Group and reason" "All" "Full access" "Moderate or low" "Desert"
wtab, title("eTable 14A. Documented Reason for the Choice of Destination by County Access") newpage ///
    note("Reasons are multiselect. Except for the first row, percentages are of transports with at least one recorded reason. Destination hospital identifiers are not in the ESO research data.")

* eTable 14B
use "$v2/work/dest_estimates.dta" if variant == "cl_only" & model == "saturated" & inlist(estimand, "d_modlow_full", "d_desert_full", "d_desert_modlow"), clear
mkci ci est lo hi 2
gen str2 t = cond(estimand == "d_modlow_full", "a", cond(estimand == "d_desert_full", "b", "c"))
gen double o = cond(outcome == "miles", 21, 31)
keep o t ci
tempfile dd
save `dd'
use "$v2/work/dest_rr_test.dta" if outcome == "closest_only" & model == "b" & contrast != "joint_chi2", clear
mkci ci est lo hi 2
gen str2 t = cond(contrast == "rrr_2v1", "a", cond(contrast == "rrr_3v1", "b", "c"))
gen double o = 13
keep o t ci
append using `dd'
save `dd', replace
use "$v2/work/dest_rr.dta" if outcome == "closest_only" & group != "both", clear
mkci ci est lo hi 2
gen str2 t = cond(contrast == "2v1", "a", cond(contrast == "3v1", "b", "c"))
gen double o = cond(group == "pregnant", 11, 12)
keep o t ci
append using `dd'
reshape wide ci, i(o) j(t) string
gen str80 c1 = "   " + cond(o == 11, "Pregnant", cond(o == 12, "Comparison", cond(o == 13, "Pregnant vs comparison, ratio of risk ratios", "Rurality-standardized contrast")))
rename (cia cib cic) (c2 c3 c4)
gen byte sec = 0
addsec 10 "Risk ratio of closest facility only, adjusted for rurality and year"
addsec 20 "Additional distance when both groups were transported to the closest facility only, miles"
addsec 30 "Additional time, same restriction, minutes"
addhead " " "Moderate or low vs full" "Desert vs full" "Desert vs moderate or low"
wtab, title("eTable 14B. Transport to the Closest Facility by County Access, and Additional Distance and Time Restricted to Transports to the Closest Facility") ///
    note("The ratio of risk ratios allows the pregnant indicator to vary by rurality. Restricted analyses use the fully interacted model in transports with closest facility as the only documented reason in both groups.")

putdocx save "$v2/results/Tables.docx", replace

log close

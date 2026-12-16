* 1_sample.do
* Builds the analytic file of pregnant and comparison transports, ESO 2023 and 2024.
* Output: work/analytic.dta, work/pool.dta, work/flow.dta, work/excluded.dta

clear all
set more off
version 16
set varabbrev off

* Set root to the project folder that contains Data/ and Desert/
global root "/path/to/project"
global data "$root/Data"
global v2   "$root/Desert"
capture mkdir "$v2/work"
capture mkdir "$v2/logs"
capture mkdir "$v2/results"
capture log close
log using "$v2/logs/1_sample.log", replace text

* Reads a large file in chunks and keeps the records listed in the key file
program define readkeep
    syntax using/, VARiables(string) KEY(string) [CHUNK(integer 2000000)]
    quietly describe using "`using'", short
    local N = r(N)
    tempfile acc
    local have 0
    forvalues first = 1(`chunk')`N' {
        local last = min(`first' + `chunk' - 1, `N')
        quietly use `variables' in `first'/`last' using "`using'", clear
        quietly merge m:1 pcrid using "`key'", keep(match) nogenerate
        if `have' quietly append using "`acc'"
        quietly save "`acc'", replace
        local have 1
    }
    use "`acc'", clear
end

* Impressions: A and B define a pregnant transport, O is any other obstetric or newborn impression
local lA `" "pre-eclampsia" "postpartum hemorrhage" "immediate postpartum hemorrhage" "'
local lB `" "labor and delivery, uncomplicated" "labor and delivery complications" "preterm labor without delivery" "preterm labor with preterm delivery" "encounter for full-term uncomplicated delivery" "pregnancy with contractions" "retained placenta without hemorrhage" "'
local lO `" "pregnancy related conditions" "pregnancy complications" "vomiting due to pregnancy" "spontaneous abortion (miscarriage)" "ectopic pregnancy" "obstetric trauma" "preterm newborn" "post-term newborn" "birth injuries to the newborn" "respiratory distress of newborn" "meconium aspiration" "neonatal cerebral depression" "neonatal withdrawal symptoms from maternal substance abuse" "'

tempfile pat key nar inc urb mcd svi pooled
local svi_2023 "2023_ESO_SVI_Scene.dta"
local svi_2024 "2024_ESO_SVI.dta"
local have 0

foreach y in 2023 2024 {
    * Patient: age 15 to 44, recorded gender female, race and ethnicity
    use pcrid age_yrs age_days gender ethnicity race_amin_ak race_asian race_black ///
        race_hispanic race_hipacisland race_white using "$data/`y'_ESO_Patient.dta", clear
    isid pcrid
    gen double age = age_yrs
    replace age = floor(age_days / 365.25) if missing(age)
    keep if inrange(age, 15, 44) & lower(strtrim(gender)) == "female"
    gen byte female = 1
    egen byte n_races = rowtotal(race_black race_white race_asian race_amin_ak race_hipacisland)
    gen byte hisp = (ethnicity == "hispanic or latino" | race_hispanic == 1)
    gen byte race5 = 5
    replace race5 = 1 if !hisp & n_races == 1 & race_black == 1
    replace race5 = 2 if hisp
    replace race5 = 3 if !hisp & (n_races >= 2 | (n_races == 1 & (race_asian == 1 | race_amin_ak == 1 | race_hipacisland == 1)))
    replace race5 = 4 if !hisp & n_races == 1 & race_white == 1
    keep pcrid age race5 female
    save `pat', replace
    keep pcrid
    save `key', replace

    * Pregnancy field, primary and secondary impressions
    readkeep using "$data/`y'_ESO_Narrative.dta", key(`key') variables(pcrid primaryimpression chiefcomplaintsystem medical_trauma pregnancy)
    save `nar', replace
    readkeep using "$data/`y'_ESO_Narrative_SecondaryImpressions.dta", key(`key') variables(pcrid secondaryimpression)
    merge 1:1 pcrid using `nar', nogenerate
    merge 1:1 pcrid using `pat', nogenerate
    gen str120 i1 = lower(strtrim(primaryimpression))
    gen str120 i2 = lower(strtrim(secondaryimpression))
    drop primaryimpression secondaryimpression
    foreach g in A B O {
        gen byte imp`g' = 0
        foreach s of local l`g' {
            quietly replace imp`g' = 1 if i1 == "`s'" | i2 == "`s'"
        }
    }
    save `nar', replace

    * Incident
    readkeep using "$data/`y'_ESO_Incident_v3.dta", key(`key') ///
        variables(pcrid agencyid runtype unitdisposition disposition crewdisposition transportdisposition ///
        transportmethod emdcomplaint dispatched_time on_scene_time depart_scene_time at_destination_time loadedmileage unitlevelofcare)
    merge 1:1 pcrid using `nar', keep(match) nogenerate
    save `inc', replace
    keep pcrid
    save `key', replace

    * Rurality and census region of the scene
    if `y' == 2023 {
        readkeep using "$data/2023_ESO_Urbanicity_GeographicRegion.dta", key(`key') variables(pcrid RUCA1 region)
        rename RUCA1 ruca1
        decode region, gen(region_s)
        drop region
        rename region_s region
    }
    else {
        import delimited using "$data/2024_ESO_Urbanicity_GeographicRegion.csv", varnames(1) stringcols(1) clear
        keep pcrid ruca1 region
        merge 1:1 pcrid using `key', keep(match) nogenerate
    }
    destring ruca1, replace force
    replace region = proper(strtrim(region))
    save `urb', replace

    * County maternity care access (March of Dimes 2026)
    import delimited using "$data/`y'_ESO_MCDR2026.csv", varnames(1) stringcols(1 2) clear
    rename maternitycareaccessdesignation mcd_s
    merge 1:1 pcrid using `key', keep(match) nogenerate
    save `mcd', replace

    * Social Vulnerability Index of the scene tract (negative codes are missing)
    readkeep using "$data/`svi_`y''", key(`key') variables(pcrid rpl_themes rpl_theme1 rpl_theme2 rpl_theme3 rpl_theme4)
    destring rpl_*, replace force
    foreach v of varlist rpl_* {
        replace `v' = . if `v' < 0
    }
    save `svi', replace

    use `inc', clear
    merge 1:1 pcrid using `urb', keep(master match) nogenerate
    merge 1:1 pcrid using `mcd', keep(master match) nogenerate
    merge 1:1 pcrid using `svi', keep(master match) nogenerate
    gen int year = `y'
    if `have' append using `pooled'
    save `pooled', replace
    local have 1
}

* Record identifiers present in both years cannot be assigned to one year and are dropped
duplicates tag pcrid, gen(dup)
drop if dup > 0
drop dup

* Pregnant: confirmed pregnancy of more than 20 weeks, or a group A or B impression
* Comparison: pregnancy field "no" and no indication of pregnancy in any field
gen byte treat = pregnancy == "yes, confirmed greater than 20 weeks" | impA | impB
gen byte signal = strpos(pregnancy, "yes") == 1 | pregnancy == "possible, unconfirmed" ///
    | impA | impB | impO | emdcomplaint == "pregnancy/childbirth"
* Pool for sensitivity analyses: comparison records with no indication of pregnancy,
* whether or not the pregnancy field reads "no". main marks the primary definition.
gen byte cmp_strict = (!signal & pregnancy == "no")
keep if treat | !signal
gen byte main = treat | cmp_strict

gen byte age_group = 1 + (age >= 20) + (age >= 30) + (age >= 40)
gen byte ruca3 = cond(inrange(ruca1, 1, 3), 1, cond(inrange(ruca1, 4, 6), 2, cond(inrange(ruca1, 7, 10), 3, .)))
label define ltreat 1 "Pregnant" 0 "Comparison"
label define lage 1 "15-19" 2 "20-29" 3 "30-39" 4 "40-44"
label define lrace 1 "Black, non-Hispanic" 2 "Hispanic" 3 "Other, non-Hispanic" 4 "White, non-Hispanic" 5 "Not documented"
label define lruca3 1 "Urban" 2 "Large rural" 3 "Small or isolated rural"
label values treat ltreat
label values age_group lage
label values race5 lrace
label values ruca3 lruca3
label var age_group "Age group, y"
label var race5 "Race and ethnicity"
label var year "Year"
label var ruca3 "Rurality of the scene"

* Transport criteria and exclusions, applied in sequence
gen byte f0 = 1
gen byte f1 = f0 & inlist(runtype, "911 response", "emergency response (primary response area)", ///
    "emergency response (mutual aid)", "emergency response (intercept)", "app - emergency response")
gen byte f2 = f1 & (unitdisposition == "patient contact made" | (unitdisposition == "" & disposition != "" ///
    & !inlist(disposition, "cancelled (no patient contact)", "cancelled (prior to arrival at scene)", ///
    "cancelled on scene/no patient found", "standby - no service or support provided", ///
    "standby - public safety, fire, or ems operational support provided", "transport non-patient, organs, etc..")))
gen byte f3 = f2 & (strpos(transportdisposition, "transport by this ems unit") == 1 ///
    | (transportdisposition == "" & inlist(disposition, "transported lights/siren", ///
    "transported no lights/siren", "transported lights/siren, downgraded", "transported no lights/siren, upgraded")))
gen byte f4 = f3 & !inlist(crewdisposition, "initiated primary care and transferred to another ems crew", ///
    "provided care supporting primary ems crew") & strpos(transportmethod, "air") != 1
gen double miles = loadedmileage if inrange(loadedmileage, 0, 300)
gen double t_transport = (at_destination_time - depart_scene_time) / 60000
replace t_transport = . if !inrange(t_transport, 0, 180)
gen byte f5 = f4 & !missing(miles, t_transport)
gen byte f6 = f5 & !missing(ruca3) & region != ""
gen byte routed = (medical_trauma != "medical")
foreach k in 1 2 {
    replace routed = 1 if i`k' == "obstetric trauma"
    replace routed = 1 if strpos(i`k', "stroke") > 0 & strpos(i`k', "heatstroke") == 0 & strpos(i`k', "sunstroke") == 0
    replace routed = 1 if strpos(i`k', "stemi") > 0 & strpos(i`k', "non-st") == 0 & strpos(i`k', "nstemi") == 0
    replace routed = 1 if inlist(i`k', "cardiac arrest", "respiratory arrest", "traumatic circulatory arrest")
    replace routed = 1 if inlist(i`k', "burn", "chemical burn", "inhalation injury (toxic gas)")
    replace routed = 1 if strpos(i`k', "injury") > 0 & strpos(i`k', "birth injuries") == 0 ///
        & strpos(i`k', "no complaints or injury") == 0
    replace routed = 1 if inlist(i`k', "multiple injuries", "concussion", "concussion with loss of consciousness", ///
        "concussion without loss of consciousness", "brain injury", "amputation of limb", ///
        "amputation of other parts of head (face, ears,etc.)", "laceration/abrasion/hematoma (minor surface trauma)")
    replace routed = 1 if inlist(i`k', "pain, acute due to trauma", "early complication of trauma", ///
        "subdural hemorrhage (traumatic)", "subarachnoid hemorrhage (traumatic)", "hemothorax (traumatic)", "pneumothorax (traumatic)")
}
gen byte f7 = f6 & !routed

* Behavioral health complaints and response time (sensitivity and descriptive analyses)
gen byte psych = lower(strtrim(chiefcomplaintsystem)) == "behavioral/psychiatric"
foreach k in 1 2 {
    foreach w in psych suicid behavioral anxiety schizo bipolar "panic" delusion hallucinat {
        replace psych = 1 if strpos(i`k', "`w'") > 0
    }
}
gen double t_response = (on_scene_time - dispatched_time) / 60000
replace t_response = . if !inrange(t_response, 0, 120)

* Records remaining after each step
postfile pf byte step str100 criterion double (pregnant comparison) using "$v2/work/flow.dta", replace
local s0 "Female patients aged 15 to 44 y, linked to the incident table"
local s1 "9-1-1 response"
local s2 "Patient contact"
local s3 "Transported by the documenting unit"
local s4 "Ground transport by the primary crew"
local s5 "Valid transport distance and transport time"
local s6 "Rurality and census region of the scene recorded"
local s7 "Not trauma, obstetric trauma, or specialty-routed impression"
forvalues k = 0/7 {
    quietly count if f`k' & treat == 1 & main
    local a = r(N)
    quietly count if f`k' & treat == 0 & main
    post pf (`k') ("`s`k''") (`a') (r(N))
}

* Transports with and without valid outcome data (step 5)
preserve
keep if f4 & main
gen byte excluded = !f5
gen byte bad_miles = missing(miles)
gen byte bad_time = missing(t_transport)
gen byte ruca3m = cond(missing(ruca3), 9, ruca3)
label define lruca3m 1 "Urban" 2 "Large rural" 3 "Small or isolated rural" 9 "Not recorded"
label values ruca3m lruca3m
label var ruca3m "Rurality of the scene"
keep treat excluded age age_group race5 year ruca3m bad_miles bad_time
compress
save "$v2/work/excluded.dta", replace
restore

keep if f7

* Covariates and strata
encode agencyid, gen(agency_n)
encode region, gen(region_n)
gen byte mcd4 = 9
replace mcd4 = 1 if strtrim(mcd_s) == "Full Access"
replace mcd4 = 2 if strtrim(mcd_s) == "Moderate Access"
replace mcd4 = 3 if strtrim(mcd_s) == "Low Access"
replace mcd4 = 4 if strtrim(mcd_s) == "Maternity Care Desert"
gen byte mcd3 = cond(mcd4 == 1, 1, cond(inlist(mcd4, 2, 3), 2, cond(mcd4 == 4, 3, 9)))
gen byte svi_q_m = cond(missing(rpl_themes), 5, 1 + (rpl_themes >= .25) + (rpl_themes >= .5) + (rpl_themes >= .75))
replace unitlevelofcare = lower(strtrim(unitlevelofcare))
gen byte crew = 3
replace crew = 1 if substr(unitlevelofcare, 1, 3) == "als" | strpos(unitlevelofcare, "critical") > 0
replace crew = 2 if substr(unitlevelofcare, 1, 3) == "bls"
label define lmcd4 1 "Full access" 2 "Moderate access" 3 "Low access" 4 "Maternity care desert" 9 "Not linked"
label define lmcd3 1 "Full access" 2 "Moderate or low access" 3 "Maternity care desert" 9 "Not linked"
label define lsvi 1 "1 (least vulnerable)" 2 "2" 3 "3" 4 "4 (most vulnerable)" 5 "Not linked"
label define lcrew 1 "Advanced life support or critical care" 2 "Basic life support" 3 "Not recorded"
label values mcd4 lmcd4
label values mcd3 lmcd3
label values svi_q_m lsvi
label values crew lcrew
label var mcd4 "County maternity care access"
label var mcd3 "County maternity care access"
label var svi_q_m "Social Vulnerability Index of the scene tract, quartile"
label var region_n "Census region"
label var crew "Level of care of the unit"
label var rpl_themes "Overall"
label var rpl_theme1 "Socioeconomic status"
label var rpl_theme2 "Household characteristics"
label var rpl_theme3 "Racial and ethnic minority status"
label var rpl_theme4 "Housing type and transportation"

* Agency x rurality x year strata with pregnant and comparison transports
egen long cell = group(agency_n ruca3 year)
bysort cell: egen long n1 = total(treat == 1 & main)
bysort cell: egen long n0 = total(treat == 0 & main)
replace main = main & n1 > 0 & n0 > 0
quietly count if treat == 1 & main
local a = r(N)
quietly count if treat == 0 & main
post pf (8) ("In agency, rurality, and year strata with both groups (analytic sample)") (`a') (r(N))
postclose pf

* Labor impression, primary or secondary
local LAB `""pregnancy with contractions", "labor and delivery, uncomplicated", "labor and delivery complications", "preterm labor without delivery", "preterm labor with preterm delivery", "encounter for full-term uncomplicated delivery""'
gen byte labor = (inlist(i1, `LAB') | inlist(i2, `LAB')) if treat == 1
* Pregnant subtype: labor, other obstetric emergency (group A or B), pregnancy over 20 weeks with another impression
gen byte subtype = cond(labor == 1, 1, cond(impA | impB, 2, 3)) if treat == 1
label define lsub 1 "Labor impression" 2 "Other obstetric emergency" 3 "Over 20 weeks, other impression"
label values subtype lsub
* Impressions flagged as behavioral health, for review
preserve
keep if psych & main & treat == 0
contract i1
gsort -_freq
export delimited using "$v2/work/psych_impressions.csv", replace
restore

keep pcrid year agencyid agency_n cell treat main cmp_strict female psych subtype t_response ///
    age age_group race5 ruca3 mcd4 mcd3 region_n ///
    rpl_themes rpl_theme1 rpl_theme2 rpl_theme3 rpl_theme4 svi_q_m miles t_transport ///
    labor crew depart_scene_time at_destination_time

* Delivery procedures among pregnant transports
tempfile ana proc
save `ana'
local have 0
foreach y in 2023 2024 {
    use pcrid year treat if treat == 1 & year == `y' using `ana', clear
    keep pcrid
    save `key', replace
    readkeep using "$data/`y'_ESO_FC_Other_v2.dta", key(`key') variables(pcrid pta treatment_name treatment_date)
    keep if lower(strtrim(treatment_name)) == "ob delivery"
    if `have' append using `proc'
    save `proc', replace
    local have 1
}
* pta (performed prior to arrival of the unit) is coded yes/no in 2023 and true/false in 2024
gen byte d_prior = inlist(lower(strtrim(pta)), "true", "yes")
gen byte d_crew = !d_prior
gen double t_deliv = treatment_date if d_crew
collapse (max) d_crew d_prior (min) t_deliv, by(pcrid)
save `proc', replace
use `ana', clear
merge 1:1 pcrid using `proc', keep(master match) nogenerate

* Delivery by the crew during transport or on scene, or before the ambulance arrived
gen byte deliv_transit = (d_crew == 1 & !missing(t_deliv, depart_scene_time, at_destination_time) ///
    & t_deliv >= depart_scene_time & t_deliv <= at_destination_time) if treat == 1
gen byte deliv_scene = (d_crew == 1 & !missing(t_deliv, depart_scene_time) & t_deliv < depart_scene_time) if treat == 1
gen byte deliv_before = (d_prior == 1 & d_crew != 1) if treat == 1
label var labor "Labor impression, primary or secondary"
label var deliv_transit "Delivery by the crew between departure from scene and arrival"
label var deliv_scene "Delivery by the crew before departure from scene"
label var deliv_before "Delivery before the ambulance arrived, none by the crew"
drop d_crew d_prior t_deliv depart_scene_time at_destination_time
compress
save "$v2/work/pool.dta", replace

* Primary analytic sample
keep if main
drop main cmp_strict female psych subtype t_response agencyid
save "$v2/work/analytic.dta", replace

log close

#' Rust (1987) Bus Replacement Data
#'
#' Monthly odometer readings and engine-replacement decisions for buses operated
#' by the Madison Metropolitan School District, as used in Rust (1987) to
#' estimate a structural model of preventive maintenance.  Used in the `ddcm`
#' bus-replacement vignette to illustrate NFXP estimation.
#'
#' @format ## `bus_raw`
#' A data table and data frame with 8,260 rows and 6 columns:
#' \describe{
#'   \item{id}{Bus identifier (integer; 104 unique buses)}
#'   \item{group}{Bus group code (numeric; encodes Rust's four bus cohorts)}
#'   \item{year}{Year of observation (1975--1985)}
#'   \item{month}{Month of observation (1--12)}
#'   \item{replace}{Engine-replacement decision: 1 = replaced, 0 = kept}
#'   \item{miles}{Cumulative odometer reading in miles at time of observation}
#' }
#' @source Rust, J. (1987). Optimal replacement of GMC bus engines: An empirical
#'   model of Harold Zurcher. \emph{Econometrica}, 55(5), 999--1033.
#'   Data via Kaggle: <https://www.kaggle.com/datasets/erichschulman/bus1234.csv>
"bus_raw"

#' CPS Basic Monthly 2022 Employment Transition Panel
#'
#' Balanced rotation-group panel constructed from the US Census Bureau Current
#' Population Survey (CPS) Basic Monthly files for January--April 2022.
#' Workers in rotation groups 1--4 (their first four survey months) are linked
#' across consecutive months via household and person identifiers, yielding
#' four monthly employment-state observations per worker.  Used in the
#' `domain-labor` vignette to illustrate a McCall job-search DDC model.
#'
#' @format ## `cps_transitions_raw`
#' A data table and data frame with 2,000 rows and 7 columns
#' (500 workers x 4 months):
#' \describe{
#'   \item{id}{Re-encoded integer person identifier (1--500)}
#'   \item{month}{Survey month: 1 = January 2022 through 4 = April 2022}
#'   \item{employed}{Employment indicator: 1 if employed (PEMLR 1--2), 0 otherwise}
#'   \item{wage_bin}{Usual weekly hours bin (1--8; NA if not employed). Derived
#'     from CPS variable PRHRUSL: 1 = <20h, 2 = varies--PT, 3 = 21--34h,
#'     4 = 35--39h, 5 = 40h (modal full-time), 6 = varies--FT,
#'     7 = 41--49h, 8 = 50+h.}
#'   \item{age_bin}{Age group: 1 = 16--24, 2 = 25--34, 3 = 35--44,
#'     4 = 45--54, 5 = 55--64}
#'   \item{education}{Educational attainment: 0 = less than high school,
#'     1 = high school diploma, 2 = some college or associate degree, 3 = BA+}
#'   \item{rotation}{CPS rotation group (1--4); equals survey month for this
#'     first-wave balanced panel}
#' }
#' @source US Census Bureau, CPS Basic Monthly Public Use Microdata, public
#'   domain (17 U.S.C. section 105).
#'   <https://www2.census.gov/programs-surveys/cps/datasets/2022/basic/>
"cps_transitions_raw"

#' County Business Patterns Entry/Exit Panel (NAICS 722, Midwest 2017--2021)
#'
#' Establishment counts and employment for NAICS 722 (Food Services and
#' Drinking Places) in six Midwestern states (IL, IN, MI, MN, OH, WI) from the
#' US Census Bureau County Business Patterns API, 2017--2021.  Net entry is
#' approximated as year-over-year change in establishment counts.  Used in the
#' `domain-io` vignette to calibrate dynamic firm entry/exit models.
#'
#' @format ## `cbp_entry_exit_raw`
#' A data table and data frame with 2,618 rows and 6 columns:
#' \describe{
#'   \item{fips}{Five-digit county FIPS code (two-digit state + three-digit
#'     county, e.g., "17001" = Adams County, Illinois)}
#'   \item{year}{Calendar year (2017--2021)}
#'   \item{estab}{Count of food-service (NAICS 722) establishments}
#'   \item{emp}{Mid-year employment count}
#'   \item{state}{Two-digit state FIPS code (character, e.g., "17" = Illinois)}
#'   \item{county}{Three-digit county FIPS code within state (character)}
#' }
#' @source US Census Bureau, County Business Patterns, public domain
#'   (17 U.S.C. section 105).
#'   <https://api.census.gov/data/2021/cbp>
"cbp_entry_exit_raw"

#' HMDA 2020 Illinois Rate/Term Refinance Originations
#'
#' A random sample of 2,000 mortgage originations from the 2020 Home Mortgage
#' Disclosure Act (HMDA) data for Illinois, filtered to rate/term refinance
#' applications that were originated (action_taken = 1) in the
#' Chicago-Naperville-Elgin MSA (CBSA 16980).  Used in the `domain-finance`
#' vignette to calibrate dynamic mortgage refinancing timing models.
#'
#' @format ## `hmda_refi_raw`
#' A data table and data frame with 2,000 rows and 7 columns:
#' \describe{
#'   \item{loan_amount}{Loan amount in dollars}
#'   \item{rate_spread}{Rate spread above the Average Prime Offer Rate (APOR)
#'     in percent; NA if the spread is at or below 1.5 percentage points
#'     (i.e., not a higher-priced mortgage loan)}
#'   \item{income}{Applicant gross annual income in $1,000s}
#'   \item{loan_to_value_ratio}{Combined loan-to-value ratio in percent;
#'     NA if not reported by the lender}
#'   \item{property_value}{Estimated property value in dollars;
#'     NA if not reported}
#'   \item{tract_minority_population_percent}{Share of the census tract
#'     population that is minority, 0--100}
#'   \item{loan_term}{Loan term in months}
#' }
#' @source Consumer Financial Protection Bureau, HMDA Data Browser,
#'   public domain (12 U.S.C. section 2803).
#'   <https://ffiec.cfpb.gov/data-browser/>
"hmda_refi_raw"

#' FDIC Call Reports Community Bank Liquidity Panel (2016 Q1--2022 Q4)
#'
#' Quarterly balance-sheet data for a balanced panel of 120 US community banks
#' with total assets between $100 million and $500 million, sourced from the
#' FDIC BankFind Suite API.  Covers 28 quarters from 2016 Q1 to 2022 Q4.
#' Used in the `domain-banking` vignette to calibrate dynamic bank liquidity
#' management models.
#'
#' @format ## `fdic_banks_raw`
#' A data table and data frame with 3,360 rows and 7 columns
#' (120 banks x 28 quarters):
#' \describe{
#'   \item{cert}{FDIC certificate number (integer bank identifier)}
#'   \item{quarter}{End-of-quarter report date in YYYYMMDD format
#'     (integer, e.g., 20160331 = 31 March 2016)}
#'   \item{asset}{Total assets in $1,000s}
#'   \item{securities}{Total investment securities in $1,000s
#'     (liquid-asset proxy)}
#'   \item{net_loans}{Net loans and leases in $1,000s}
#'   \item{eqtot}{Total equity capital in $1,000s}
#'   \item{ID}{FDIC composite row identifier (character,
#'     format \dQuote{cert_YYYYMMDD})}
#' }
#' @source FDIC BankFind Suite API, public domain (12 U.S.C. section 1817).
#'   <https://banks.data.fdic.gov/api/>
"fdic_banks_raw"

#' EIA RECS 2020 Residential Heating Equipment Microdata
#'
#' A cleaned subset of 3,000 households from the US Energy Information
#' Administration Residential Energy Consumption Survey (RECS) 2020
#' public-use microdata.  Contains discretised housing and heating-equipment
#' characteristics suitable for a dynamic appliance-upgrade DDC model, where
#' households decide whether to replace their space-heating equipment.  Used
#' in the `domain-energy` vignette.
#'
#' @format ## `recs_energy_raw`
#' A data table and data frame with 3,000 rows and 8 columns:
#' \describe{
#'   \item{hh_id}{Sequential household identifier (integers 1--3,000;
#'     re-encoded from the original RECS DOEID)}
#'   \item{yearmade_bin}{Home vintage bin derived from YEARMADERANGE:
#'     1 = pre-1950, 2 = 1950--1959, 3 = 1960--1969, 4 = 1970--1979,
#'     5 = 1980--1989, 6 = 1990--1999, 7 = 2000--2009,
#'     8 = 2010--2015, 9 = 2016+}
#'   \item{heating_fuel}{Main space-heating fuel: 1 = natural gas,
#'     2 = fuel oil, 3 = electricity, 4 = wood or other}
#'   \item{equip_age}{Heating equipment age bin: 1 = 0--4 years,
#'     2 = 5--9 years, 3 = 10--19 years, 4 = 20+ years}
#'   \item{urban}{Urban location indicator: 1 = urban area, 0 = rural or
#'     urban cluster}
#'   \item{sqft_bin}{Conditioned floor area bin: 1 = <800, 2 = 800--1,399,
#'     3 = 1,400--1,999, 4 = 2,000--2,999, 5 = 3,000+ sq ft}
#'   \item{has_ac}{Air conditioning indicator: 1 = has AC, 0 = none}
#'   \item{totsqft_en}{Total conditioned floor space in square feet
#'     (continuous, from TOTSQFT_EN)}
#' }
#' @source US Energy Information Administration, Residential Energy
#'   Consumption Survey 2020, public domain (17 U.S.C. section 105).
#'   <https://www.eia.gov/consumption/residential/data/2020/>
"recs_energy_raw"

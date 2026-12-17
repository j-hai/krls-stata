*! Regression tests for the 1.04 fixes: kpredict row alignment, kpredict [if],
*! and the scale of e(Looloss).
*!
*! Every check is an assert, so the do-file stops at the first failure.
*! Success is the line "ALL 1.04 TESTS PASSED" at the end of the log.
*!
*! How to run from repo root:
*!   /Applications/Stata/StataMP.app/Contents/MacOS/stata-mp -b do dev/05_kpredict_looloss_tests.do
*!
*! Reference values marked [R] come from the R package KRLS 1.7-2 with
*! sigma = 4 and approx = "none"; those marked [1.01] are from
*! dev/baseline_1.01.txt.

clear all
set more off

adopath ++ "`c(pwd)'/k"
which krls
which kpredict

local X rgdp60 tradeshare yearsschool assassinations

* -------------------- 1: estimation results unchanged --------------------
use "g/growthdata.dta", clear
quietly summarize growth
scalar sdgrowth = r(sd)

krls growth `X'
assert reldif(e(R2),      0.5237911523) < 1e-8      // [1.01]
assert reldif(e(lambda),  0.4805161997) < 1e-8      // [1.01]
matrix O = e(Output)
assert reldif(O[3,1], 0.4439403707) < 1e-8          // [1.01]
assert reldif(O[3,2], 0.0815132546) < 1e-8          // [1.01]

* -------------------- 2: Looloss is a sum of squares --------------------
assert reldif(e(Looloss), 184.9649475533) < 1e-7    // [R]
* 1.01-1.03 reported the same quantity divided by sd(y)
assert reldif(e(Looloss), 97.4977706922 * sdgrowth) < 1e-7

krls growth `X', lambda(0.5) suppress
scalar loo1 = e(Looloss)
assert reldif(loo1, 184.9033377029) < 1e-7          // [R]
* Rescaling the outcome by 10 rescales squared errors by 100
generate double growth10 = 10 * growth
krls growth10 `X', lambda(0.5) suppress
assert reldif(e(Looloss), 100 * loo1) < 1e-7

* -------------------- 3: in-sample results survive re-sorting --------------------
use "g/growthdata.dta", clear
generate long id = _n
krls growth `X', suppress
kpredict fit0
kpredict se0, se
kpredict res0, residuals
assert reldif(res0, growth - fit0) < 1e-8
quietly correlate growth fit0
assert r(rho) > 0.7
assert !missing(se0) & se0 > 0

foreach order in yearsschool growth country_name {
	gsort -`order' id
	kpredict fit1
	kpredict se1, se
	kpredict res1, residuals
	assert reldif(fit1, fit0) < 1e-8
	assert reldif(se1,  se0)  < 1e-8
	assert reldif(res1, res0) < 1e-8
	drop fit1 se1 res1
}

* Still correct after training rows are dropped or edited
sort id
replace rgdp60 = 99999 in 1
kpredict fit1
assert reldif(fit1, fit0) < 1e-8 if id > 1
assert reldif(fit1, fit0) > 1e-8 if id == 1
drop fit1
keep if id > 40
kpredict fit1
assert reldif(fit1, fit0) < 1e-8

* -------------------- 4: ties in the outcome --------------------
use "g/growthdata.dta", clear
generate long id = _n
generate double ygroup = round(growth)
krls ygroup `X', suppress
kpredict fit0
gsort ygroup -id
kpredict fit1
assert reldif(fit1, fit0) < 1e-8

* -------------------- 5: out-of-sample predictions --------------------
use "g/growthdata.dta", clear
generate long id = _n
generate byte insample = id > 5
krls growth `X' if insample, lambda(0.5) suppress
kpredict fit0
kpredict se0, se
* [R]
assert reldif(fit0[1], 1.5726884227) < 1e-7
assert reldif(fit0[2], 2.4809067486) < 1e-7
assert reldif(fit0[3], 2.0628887157) < 1e-7
assert reldif(fit0[4], 1.5746443922) < 1e-7
assert reldif(fit0[5], 1.8323226839) < 1e-7
assert reldif(se0[1],  0.6113197066) < 1e-7
assert reldif(se0[2],  0.5498606556) < 1e-7
assert reldif(se0[3],  0.6067560753) < 1e-7
assert reldif(se0[4],  0.5619355959) < 1e-7
assert reldif(se0[5],  0.5382937080) < 1e-7

gsort -yearsschool id
kpredict fit1
kpredict se1, se
assert reldif(fit1, fit0) < 1e-8
assert reldif(se1,  se0)  < 1e-8

* -------------------- 6: [if] selects the rows to predict --------------------
kpredict fit_out if !insample
kpredict fit_in  if insample & yearsschool > 3
assert reldif(fit_out, fit0) < 1e-8 if !insample
assert missing(fit_out)             if insample
assert reldif(fit_in, fit0) < 1e-8  if insample & yearsschool > 3
assert missing(fit_in)              if !(insample & yearsschool > 3)
kpredict fit_none if id > 1000
assert missing(fit_none)

* -------------------- 7: missing values --------------------
use "g/growthdata.dta", clear
generate long id = _n
replace tradeshare = . in 3
replace growth = . in 7
krls growth `X', suppress
assert e(sample) == !inlist(id, 3, 7)
kpredict fit0
kpredict se0, se
kpredict res0, residuals
assert missing(fit0) == (id == 3)
assert missing(se0)  == (id == 3)
assert missing(res0) == inlist(id, 3, 7)
gsort -growth id
kpredict fit1
assert reldif(fit1, fit0) < 1e-8 if id != 3
assert missing(fit1) if id == 3

* -------------------- 8: options --------------------
kpredict fit2, fitted
assert fit2 == fit1
capture kpredict bad, se residuals
assert _rc == 198
capture confirm variable bad
assert _rc != 0
capture kpredict fit2
assert _rc == 110
quietly regress growth yearsschool
capture kpredict bad
assert _rc == 301

display as result "ALL 1.04 TESTS PASSED"

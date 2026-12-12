*! cnma_test v1.4 — thin wrapper; routes to cnma_smdfix_test; supports interaction()
*! version 1.4  08dec2026  Ammarin Thakkinstian
program define cnma_test
    syntax [anything] [, INTERAction(string) *]
    if "`e(cmd)'" != "cnma" error 301
    cnma_smdfix_test `anything', `options'
    if `"`interaction'"' != "" {
        cnma_interact `interaction'
    }
end

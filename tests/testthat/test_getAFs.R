test_that("getAFs includes nv betas and preserves rs and CCS output", {
    sdf <- SigDF(data.frame(
        Probe_ID = c("nv-test_TC11", "cg-test", "rs123", "nv-test2_TO21"),
        MG = c(30, 40, NA, NA), MR = c(80, 10, NA, NA),
        UG = c(70, 60, 25, 90), UR = c(20, 90, 75, 10),
        col = c("R", "G", "2", "2"), mask = c(FALSE, FALSE, FALSE, TRUE)),
        platform = "EPICv2")
    for (masked in c(TRUE, FALSE)) {
        expected <- getBetas(sdf, mask = masked)[c(1, 3, 4)]
        expect_identical(getAFs(sdf, mask = masked),
            c(expected, getAFTypeIbySumAlleles(sdf)))
    }
    legacy <- sdf[c(2, 3), ]
    expect_identical(getAFs(legacy),
        c(getBetas(legacy)["rs123"], getAFTypeIbySumAlleles(legacy)))
})

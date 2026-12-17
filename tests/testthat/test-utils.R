test_that(".split_into_batches() splits values into batches of at most the given size", {
    expect_equal(.split_into_batches(character(0), 100), list())
    expect_equal(.split_into_batches(c("a", "b"), 100), list(c("a", "b")))
    expect_equal(.split_into_batches(as.character(1:5), 2),
                 list(c("1", "2"), c("3", "4"), "5"))
})

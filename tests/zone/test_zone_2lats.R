library(tinytest)
suppressPackageStartupMessages(library(orange))

# both positive
expect_silent(basic <- zone(c(30, 50)))
expect_silent(basicReversed <- zone(c(50, 30)))
expect_equal(basic, basicReversed)
# one negative
expect_silent(neg <- zone(c(-30, 50)))
expect_silent(same <- zone(c(50, 50)))


# Loads of errors
# Too long vector
expect_error(zone(c(30, 50, 30)))

# Too short vector
expect_error(zone(c(30)))

# out of bounds
expect_error(zone(c(30, 92)))
expect_error(zone(c(30, -92)))

# missing
expect_silent(mis <- zone(as.numeric(c(NA, NA))))
expect_equal(as.numeric(mis), as.numeric(c(NA, NA)))


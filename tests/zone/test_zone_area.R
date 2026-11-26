library(tinytest)
suppressPackageStartupMessages(library(orange))


CapArea <- orange:::CapArea
authRadius <- orange:::authRadius



################################################################################
# Full sphere
################################################################################
expect_silent(z <- zone(c(-90, 90)))
expect_silent(ar <- area(z, metric="prop"))
expect_true(is.null(names(ar)))
expect_equal(ar, 1)

################################################################################
# Hemispheres
################################################################################
# North
expect_silent(z <- zone(c(0, 90)))
expect_silent(ar <- area(z, metric="prop"))
expect_true(is.null(names(ar)))
expect_equal(ar, 0.5)

# South
expect_silent(z <- zone(c(0, -90)))
expect_silent(ar <- area(z, metric="prop"))
expect_true(is.null(names(ar)))
expect_equal(ar, 0.5)


################################################################################
# Northern hemisphere quarters 
################################################################################
expect_silent(z <- zone(c(0, 30)))
expect_silent(ar <- area(z, metric="prop"))
expect_true(is.null(names(ar)))
expect_equal(ar, 0.25)

expect_silent(z <- zone(c(30, 90)))
expect_silent(ar <- area(z, metric="prop"))
expect_true(is.null(names(ar)))
expect_equal(ar, 0.25)


################################################################################
# Southern hemisphere quarters 
################################################################################
expect_silent(z <- zone(c(0, -30)))
expect_silent(ar <- area(z, metric="prop"))
expect_true(is.null(names(ar)))
expect_equal(ar, 0.25)

expect_silent(z <- zone(c(-30, -90)))
expect_silent(ar <- area(z, metric="prop"))
expect_true(is.null(names(ar)))
expect_equal(ar, 0.25)


################################################################################
# Northern hemisphere generals - Additivity
################################################################################

expect_silent(z1 <- zone(c(10, 30)))
expect_silent(ar1 <- area(z1, metric="prop"))
expect_silent(z2 <- zone(c(30, 40)))
expect_silent(ar2 <- area(z2, metric="prop"))
expect_silent(zBoth <- zone(c(10, 40)))
expect_silent(aBoth <- area(zBoth, metric="prop"))

expect_equal(aBoth, ar1 + ar2)

################################################################################
# Southern hemisphere generals - Additivity
################################################################################

expect_silent(z1 <- zone(c(-10, -30)))
expect_silent(ar1 <- area(z1, metric="prop"))
expect_silent(z2 <- zone(c(-30, -40)))
expect_silent(ar2 <- area(z2, metric="prop"))
expect_silent(zBoth <- zone(c(-10, -40)))
expect_silent(aBoth <- area(zBoth, metric="prop"))

expect_equal(aBoth, ar1 + ar2)


################################################################################
# Dual hemisphere additivity - Additivity
################################################################################

expect_silent(z1 <- zone(c(0, 20)))
expect_silent(ar1 <- area(z1, metric="prop"))
expect_silent(z2 <- zone(c(0, -20)))
expect_silent(ar2 <- area(z2, metric="prop"))
expect_silent(zBoth <- zone(c(20, -20)))
expect_silent(aBoth <- area(zBoth, metric="prop"))

expect_equal(aBoth, ar1 + ar2)



################################################################################
# Different outputs
################################################################################
spheresurf <- authRadius^2* 4 *pi
expect_silent(z <- zone(c(-90, 90)))
expect_silent(ar <- area(z, metric="area"))
expect_equal(spheresurf, ar)

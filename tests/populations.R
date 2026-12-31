source(system.file("examples", "populations.R", package = "IntegrativeITR", mustWork = TRUE))
demo <- population_demo()
stopifnot(identical(demo, population_demo()), nrow(demo) == 5L,
          demo$absent_2[which(demo$level == "c")])

# Unequal sizes, a range endpoint shared by both trials and a constant.
a <- data.frame(x = 1:3, constant = 3, g = factor(c("a", "b", "a")),
                id = 1:3, A = c(1, -1, 1), Y = NA_real_)
b <- data.frame(g = factor(c("b", "b", "c", "c")), constant = 4,
                x = c(2, 3, 4, 5))
vars <- c("x", "constant", "g")
tab <- compare_baselines(a, b, vars)
stopifnot(identical(tab, compare_baselines(a[vars], b[vars], vars)),
          identical(tab$variable, c("x", "constant", "g", "g", "g")),
          tab$mean_1[1] == 2, tab$mean_2[1] == 3.5,
          abs(tab$pooled_sd[1] - sqrt(4/3)) < 1e-12,
          abs(tab$smd[1] + 1.5 / sqrt(4/3)) < 1e-12,
          tab$frac_1_outside_2[1] == 1/3, tab$frac_2_outside_1[1] == 1/2,
          tab$pooled_sd[2] == 0, is.na(tab$smd[2]),
          tab$frac_1_outside_2[2] == 1, tab$frac_2_outside_1[2] == 1,
          identical(tab$level[3:5], c("a", "b", "c")),
          max(abs(tab$mean_1[3:5] - c(2/3, 1/3, 0))) < 1e-12,
          identical(tab$mean_2[3:5], c(0, .5, .5)),
          identical(tab$absent_1[3:5], c(FALSE, FALSE, TRUE)),
          identical(tab$absent_2[3:5], c(TRUE, FALSE, FALSE)),
          all(is.na(tab$frac_2_outside_1[3:5])))
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(bad(compare_baselines(a, b, "id")),
          bad(compare_baselines(a, b, c("x", "x"))),
          bad(compare_baselines(a, transform(b, x = Inf), vars)),
          bad(compare_baselines(a, transform(b, x = NA), vars)),
          bad(compare_baselines(a, transform(b, g = as.numeric(g)), vars)))

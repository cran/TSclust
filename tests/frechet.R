library(TSclust)

x <- c(0, 1, 1)
y <- c(0, 0, 1)
stopifnot(
    diss.FRECHET(x, x) == 0,
    diss.FRECHET(x, y, timeScale = 0) == 0,
    isTRUE(all.equal(diss.FRECHET(x, y), 0.1)),
    diss.FRECHET(x, y, timeScale = 2) == 1,
    diss.FRECHET(0, c(3, 4), timeScale = 3) == 5,
    diss.FRECHET(c(3, 4), 0, 3, "sum") == 8,
    diss.FRECHET(c(0, NA, 1), c(0, 1), timeScale = 2) == 2,
    diss.FRECHET(ts(x), ts(y)) == diss.FRECHET(x, y),
    diss.CORT(x, y, k = 0, deltamethod = "Frechet") == diss.FRECHET(x, y)
)

d <- diss(list(0, c(3, 4)), "FRECHET", timeScale = 3, FrechetSumOrMax = "sum")
stopifnot(inherits(d, "dist"), as.numeric(d) == 8)

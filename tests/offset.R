# offset() in marginal_coefs(), predict() and effectPlotData()
library("GLMMadaptive")

set.seed(1)
n <- 100
d <- data.frame(id = rep(seq_len(n), each = 5), x = rnorm(5 * n),
                t = runif(5 * n, 1, 20))
b <- rnorm(n, 0, 0.5)
d$y <- rpois(5 * n, d$t * exp(0.2 + 0.3 * d$x + b[d$id]))
m <- mixed_model(y ~ x + offset(log(t)), random = ~ 1 | id, data = d,
                 family = poisson())

# for a log link and random intercepts only the intercept changes
betas <- marginal_coefs(m, cores = 1)$betas
stopifnot(abs(betas - fixef(m) - c(m$D[1, 1] / 2, 0)) < 0.05)

nd <- data.frame(x = 0, t = c(1, 10))
pred <- predict(m, nd, type = "marginal", cores = 1)
stopifnot(all.equal(unname(pred), exp(betas[[1]]) * nd$t))

for (marginal in c(TRUE, FALSE)) {
    eff <- effectPlotData(m, nd, marginal = marginal, cores = 1)
    stopifnot(all.equal(diff(eff$pred), log(10)),
              all.equal(diff(eff$low), log(10)),
              all.equal(diff(eff$upp), log(10)))
}

d$y <- d$y * rbinom(5 * n, 1, 0.7)
m_zi <- mixed_model(y ~ x + offset(log(t)), random = ~ 1 | id, data = d,
                    family = zi.poisson(), zi_fixed = ~ 1)
for (marginal in c(TRUE, FALSE)) {
    eff <- effectPlotData(m_zi, nd, marginal = marginal, cores = 1)
    stopifnot(all.equal(diff(eff$pred), log(10)))
}

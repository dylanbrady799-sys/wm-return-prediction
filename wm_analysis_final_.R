# WM log returns
library(quantmod); library(lmtest); library(car)

# Data
from <- as.Date("2016-08-01"); to <- as.Date("2026-10-31")
last  <- function(v) tail(v, 1)
fetch <- function(id, src = "FRED", f = last) {  # monthly series
  x <- getSymbols(id, src = src, from = from, to = to + 1, auto.assign = FALSE)
  if (src == "yahoo") x <- Ad(x)
  x <- na.omit(x[index(x) >= from & index(x) <= to, 1])
  aggregate(zoo(as.numeric(x), index(x)), as.yearmon, f)
}
dlog <- function(z) diff(log(z))

wm    <- getSymbols("WM", src = "yahoo", from = from, to = to + 1, auto.assign = FALSE)
wm_d  <- diff(log(zoo(as.numeric(Ad(wm)), index(wm))))  # daily returns
vix   <- fetch("VIXCLS")
fedt  <- fetch("DFEDTARU")

z <- merge(
  wm_ret     = dlog(fetch("WM", "yahoo")),
  sp500_ret  = dlog(fetch("^GSPC", "yahoo")),
  vix_chg    = diff(vix),
  dgs10_chg  = diff(fetch("DGS10")),
  slope      = fetch("T10Y2Y"),
  cpi_infl   = dlog(fetch("CPIAUCSL")),
  baa_chg    = diff(fetch("BAA10Y")),
  usd_ret    = dlog(fetch("DTWEXBGS")),
  indpro_g   = dlog(fetch("INDPRO")),
  houst_g    = dlog(fetch("HOUST")),
  unrate_chg = diff(fetch("UNRATE")),
  umcs_chg   = diff(fetch("UMCSENT")),
  retail_g   = dlog(fetch("RSAFS")),
  xli_ret    = dlog(fetch("XLI", "yahoo")),
  rsg_ret    = dlog(fetch("RSG", "yahoo")),
  diesel_chg = dlog(fetch("GASDESW", f = mean)),
  natgas_chg = dlog(fetch("MHHNGSP")),
  paper_chg  = dlog(fetch("WPU0912")),
  wm_volchg  = dlog(aggregate(zoo(as.numeric(Vo(wm)), index(wm)), as.yearmon, sum)),
  wm_rvol    = aggregate(na.omit(wm_d), as.yearmon, sd),
  vix_level  = vix,
  fed_chg    = diff(fedt)
)

d    <- as.data.frame(z)
lag1 <- function(v) c(NA, head(v, -1))
mon  <- as.integer(format(as.Date(index(z)), "%m"))

dat <- as.data.frame(lapply(d[2:20], lag1))  # lagged
dat$wm_ret_lag <- lag1(d$wm_ret)
dat$high_vix   <- factor(lag1(d$vix_level) > 25, labels = c("normal", "high"))
dat$fed        <- relevel(factor(sign(lag1(d$fed_chg)), levels = c(-1, 0, 1),
                                 labels = c("cut", "hold", "hike")), "hold")
dat$quarter    <- factor(paste0("Q", (mon - 1) %/% 3 + 1))
dat$earnings   <- factor(mon %in% c(2, 4, 7, 10), labels = c("no", "yes"))
dat$wm_ret     <- d$wm_ret
rownames(dat)  <- as.character(index(z))  # month labels

dat <- dat[index(z) >= as.yearmon("2016-11"), ]
miss <- !complete.cases(dat)
cat("Months dropped for missing data:", sum(miss), "\n")
for (r in rownames(dat)[miss])  # which month, and which series is missing
  cat(r, ":", names(dat)[is.na(dat[r, ])], "\n")
dat <- na.omit(dat)
cat("Observations used:", nrow(dat), "\n")

# Save final dataset
write.csv(data.frame(month = rownames(dat), dat), "wm_data.csv", row.names = FALSE)

# Regression
check <- function(m, tag) {
  print(round(coef(summary(m)), 4))  # estimates, SE, t tests
  print(summary(m))  # F test, R2
  png(paste0(tag, "_diagnostics.png"), 1600, 1400, res = 180)
  par(mfrow = c(2, 2)); plot(m); dev.off()  # plots
  png(paste0(tag, "_acf.png"), 1200, 900, res = 180)
  acf(resid(m), main = paste("ACF of residuals:", tag)); dev.off()
  print(bptest(m))  # variance
  print(dwtest(m))  # autocorrelation
  if (length(coef(m)) > 2) print(vif(m))  # VIF
  sum(resid(m)^2)  # SSR
}

full     <- lm(wm_ret ~ ., data = dat)
ssr_full <- check(full, "full")

# Reduced model
reduced <- full
repeat {
  p <- drop1(reduced, test = "F")[-1, "Pr(>F)", drop = FALSE]
  if (nrow(p) == 0 || max(p[, 1]) <= 0.05) break
  reduced <- update(reduced, paste(". ~ . -", rownames(p)[which.max(p[, 1])]))
}
ssr_red <- check(reduced, "reduced")
print(anova(reduced, full))  # partial F

# Time series
ar1 <- arima(dat$wm_ret, order = c(1, 0, 0)); print(ar1)
ma1 <- arima(dat$wm_ret, order = c(0, 0, 1)); print(ma1)

# SSR
print(data.frame(
  model = c("Full regression", "Reduced regression", "AR(1)", "MA(1)"),
  SSR   = c(ssr_full, ssr_red, sum(resid(ar1)^2), sum(resid(ma1)^2))
))


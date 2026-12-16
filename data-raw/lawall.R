## lawall: Lawall, Turnbull-Dugarte, Foos and Townsley (2025), the field experiment, email recipients only.
## Source: Harvard Dataverse, doi:10.7910/DVN/LFT8R2 ("Replication Data for: Negative Political Identities and Costly
## Political Action"), file fieldexpdata.csv, license CC0 1.0. Run from the package root with the CSV's path:
## Rscript data-raw/lawall.R <path to fieldexpdata.csv>
csv <- commandArgs(TRUE)[1]
stopifnot(unname(tools::md5sum(csv)) == "e6b489ac0f26221425f0f2ee8d65e9ca")
d <- utils::read.csv(csv)
e <- d[d$treat_email == 1, ]
stopifnot(nrow(e) == 71952)
## cumulative donations counted from the start of day -7 (days -7..-1 before the email, 1..14 after)
pre <- sapply(1:7, function(k) e[[paste0("pret_donation_nr", k, "days")]])
post <- sapply(1:14, function(k) e[[paste0("donation_nr", k, "days")]])
dpre <- pre - cbind(0, pre[, 1:6])
cp <- t(apply(dpre[, 7:1], 1, cumsum))
Y <- cbind(cp, pre[, 7] + post)
storage.mode(Y) <- "integer"
colnames(Y) <- c(paste0("don_m", 7:1), paste0("don_", 1:14))
lawall <- data.frame(id = seq_len(nrow(e)), negative = as.integer(e$treat_negative),
                     issue = as.integer(e$treat_issue), block = as.integer(e$block),
                     member = as.integer(e$dem_member), fundraiser = as.integer(e$dem_fundraiser),
                     membership_amount = e$dem_membership_amount_num,
                     volunteer = as.integer(e$dem_pret.volunteer), donor_1yr = as.integer(e$pret_donor1year),
                     double_ask = as.integer(e$treat_dblask), region = factor(e$dem_region), Y)
save(lawall, file = "data/lawall.rda", compress = "xz")

"""Writes R/bayesLife-copies.R: the functions of bayesLife 5.3-1 that lifexR copies, verbatim but
for the edits listed here, each marked '# lifexR' in the copy.

Run from r/lifexR with the path of bayesLife's unpacked source (the CRAN tarball, SHA-256
2b5e573993926b4faf3867ce1ca9ac12b93432b5a84a5041a42054af604ed765):

    python3 -I tools/copy_bayesLife.py <bayesLife source folder>

Every edit must apply exactly once, so a new bayesLife release that changes a copied function
stops this script at the function and the edit to review.  The copies run in an environment whose
parent is bayesLife's namespace (R/zzz.R), so they call bayesLife's internal functions under their
own names, and the other copies (lifexR's) where a copy calls one.
"""

import sys
from pathlib import Path

# (file, function) in the order they are written
COPIES = [
    ("R/run_mcmc.R", "run.e0.mcmc.extra"),
    ("R/run_mcmc.R", "e0.mcmc.run.chain.extra"),
    ("R/mcmc_estimate.R", "e0.mcmc.sampling.extra"),
    ("R/projection_fcns.R", "e0.predict"),
    ("R/projection_fcns.R", "e0.predict.extra"),
    ("R/projection_fcns.R", "run.e0.projection.for.all.countries"),
    ("R/projection_fcns.R", "make.e0.prediction"),
    ("R/projection_fcns.R", "e0.jmale.estimate"),
    ("R/projection_fcns.R", "e0.jmale.predict"),
    ("R/projection_fcns.R", ".do.e0.jmale.predict.extra"),
    ("R/projection_fcns.R", ".do.jmale.predict"),
]

ENGINE = (
    "    if (.lx_use_bayesLife()) return(.lx_bayesLife(\"{f}\", match.call(), parent.frame())) # lifexR\n"
    "    .lx_check_version(\"{f}\")                                                       # lifexR\n"
)

EDITS = {
    "run.e0.mcmc.extra": [
        ("verbose = FALSE, verbose.iter = 100, ...) {\n",
         "verbose = FALSE, verbose.iter = 100, ...) {\n" + ENGINE.format(f="run.e0.mcmc.extra")),
        ("    mcmc.set <- get.e0.mcmc(sim.dir)\n",
         "    mcmc.set <- get.e0.mcmc(sim.dir)\n"
         "    .lx_check_annual(mcmc.set$meta, \"run.e0.mcmc.extra\")                             # lifexR\n"
         "    lx.cfg <- .lx_enter(\"run.e0.mcmc.extra\", parallel, nr.nodes, list(...))          # lifexR\n"
         "    on.exit(.lx_leave(lx.cfg), add = TRUE)                                          # lifexR\n"),
        ("\tif (parallel) { # run chains in parallel\n",
         "\tif (FALSE) { # lifexR: was 'if (parallel)'; lifexR runs the chains in this process\n"),
        ("\tmcmc.set$meta <- meta\n\tcat('\\n')\n\tinvisible(mcmc.set)\n",
         "\tmcmc.set$meta <- meta\n\tcat('\\n')\n"
         "\t.lx_record(lx.cfg, sim.dir, list(countries = meta$regions$country_code[Eini$index])) # lifexR\n"
         "\tinvisible(mcmc.set)\n"),
    ],
    "e0.mcmc.sampling.extra": [
        ("\tDLdata <- get.DLdata.for.estimation(mcenv$meta, countries)\n",
         "\t# lifexR: lifex updates the countries (Triangle.k.z.c.update), a chunk of iterations at a\n"
         "\t# time, given the hyperparameters picked above; bayesLife's code stores every iteration.\n"
         "\tlx.extra <- .lx_extra_start(mcenv, countries)                                   # lifexR\n"
         "\tlx.worlds <- .lx_extra_worlds(hyperparameters, niter)                           # lifexR\n"
         "\tlx.chunk <- .lx_buffer_size(mcenv$meta)                                         # lifexR\n"),
        ("\t\tunblock.gtk('bDem.e0mcmcExtra')\n"
         "\t\t# set hyperparameters for this iteration\n"
         "        for (par in hyperparameter.names) {\n"
         "        \tif(is.null(dim(hyperparameters[[par]]))) {\n"
         "        \t\tmcenv[[par]] <- hyperparameters[[par]][iter]\n"
         "        \t} else {\n"
         "        \t\tmcenv[[par]] <- hyperparameters[[par]][iter,]\n"
         "        \t}\n"
         "        }\n"
         "\t\t\t\t\t\t\n"
         "\t\t# Update Triangle.c, k.c and z.c using slice sampling\n"
         "\t\t###########################################\n"
         "\t\tfor(country in countries) {\n"
         "\t\t\tTriangle.k.z.c.update(mcenv, country, DLdata=DLdata)\n"
         "\t\t}\n",
         "\t\tunblock.gtk('bDem.e0mcmcExtra')\n"
         "\t\t# lifexR: the hyperparameters of this iteration and Triangle.k.z.c.update for each\n"
         "\t\t# country are lifex's, run for a chunk of iterations at its first\n"
         "\t\tif ((iter - 1) %% lx.chunk == 0)                                               # lifexR\n"
         "\t\t\tlx.pars <- .lx_extra_advance(lx.extra,                                    # lifexR\n"
         "\t\t\t\tlx.worlds[iter:min(niter, iter + lx.chunk - 1), , drop = FALSE])         # lifexR\n"
         "\t\tlx.this <- lx.pars[, , (iter - 1) %% lx.chunk + 1, drop = FALSE]               # lifexR\n"
         "\t\tmcenv$Triangle.c[, countries] <- lx.this[1:4, , 1]                             # lifexR\n"
         "\t\tmcenv$k.c[countries] <- lx.this[5, , 1]                                        # lifexR\n"
         "\t\tmcenv$z.c[countries] <- lx.this[6, , 1]                                        # lifexR\n"),
    ],
    "e0.predict": [
        ("                       seed = NULL, verbose = TRUE, ...){\n",
         "                       seed = NULL, verbose = TRUE, ...){\n" + ENGINE.format(f="e0.predict")),
        ("\t\tmcmc.set <- get.e0.mcmc(sim.dir, low.memory=low.memory, verbose=verbose)\n\t}\n",
         "\t\tmcmc.set <- get.e0.mcmc(sim.dir, low.memory=low.memory, verbose=verbose)\n\t}\n"
         "    .lx_check_annual(mcmc.set$meta, \"e0.predict\")                                    # lifexR\n"
         "    lx.cfg <- .lx_enter(\"e0.predict\")                                                # lifexR\n"
         "    on.exit(.lx_leave(lx.cfg), add = TRUE)                                          # lifexR\n"),
        ("\tif(predict.jmale && mcmc.set$meta$sex == 'F')\n"
         "\t\tpred <- e0.jmale.predict(pred, ..., save.as.ascii = save.as.ascii, verbose = verbose)\n"
         "\tinvisible(pred)\n",
         "\tif(predict.jmale && mcmc.set$meta$sex == 'F')\n"
         "\t\tpred <- e0.jmale.predict(pred, ..., save.as.ascii = save.as.ascii, verbose = verbose)\n"
         "\t.lx_record(lx.cfg, pred$output.directory, list(nr.traj = pred$nr.traj, burnin = burnin)) # lifexR\n"
         "\tinvisible(pred)\n"),
    ],
    "e0.predict.extra": [
        ("\t\t\t\t\tcountries = NULL, save.as.ascii = 1000, verbose = TRUE, ...) {\n",
         "\t\t\t\t\tcountries = NULL, save.as.ascii = 1000, verbose = TRUE, ...) {\n"
         + ENGINE.format(f="e0.predict.extra")),
        ("\tif(is.null(mcmc.set))\n\t\tstop('Error in \"sim.dir\" argument.')\n",
         "\tif(is.null(mcmc.set))\n\t\tstop('Error in \"sim.dir\" argument.')\n"
         "    .lx_check_annual(mcmc.set$meta, \"e0.predict.extra\")                              # lifexR\n"
         "    lx.cfg <- .lx_enter(\"e0.predict.extra\")                                          # lifexR\n"
         "    on.exit(.lx_leave(lx.cfg), add = TRUE)                                          # lifexR\n"),
        ("\tcat('\\nPrediction stored into', pred$output.directory, '\\n')\n"
         "\tinvisible(bayesLife.prediction)\n",
         "\tcat('\\nPrediction stored into', pred$output.directory, '\\n')\n"
         "\t.lx_record(lx.cfg, pred$output.directory,                                       # lifexR\n"
         "\t           list(countries = mcmc.set$meta$regions$country_code[countries.idx]))  # lifexR\n"
         "\tinvisible(bayesLife.prediction)\n"),
    ],
    "run.e0.projection.for.all.countries": [
        ("        gui.options <- list()\n",
         "        gui.options <- list()\n"
         "        lx.rng <- .lx_rng_session()  # lifexR: lifex's seed for this prediction, or R's generator\n"),
        ("            for(j in 1:nr_simu) {\n"
         "                trajectories[1,j] <- all.e0[this.T_end]\n"
         "                if(nmissing == 0 && this.Tc_end > le0.matrix) { # use observed data on projection spots\n"
         "                    trajectories[2:(lall.e0 - le0.matrix+1),j]<- all.e0[(le0.matrix+1):lall.e0]\n"
         "                    proj.idx <- (lall.e0 - le0.matrix + 2):(this.nr_project+1)\n"
         "                    last.val.idx <- lall.e0\n"
         "                } else {\n"
         "                    proj.idx <- 2:(this.nr_project+1)\n"
         "                    last.val.idx <- this.T_end\n"
         "                }\n"
         "                trajectories[proj.idx, j] <- do.call(traj.fun, list(x = cs.par.values[j,], \n"
         "                                                                    l.start = all.e0[last.val.idx], \n"
         "                                                                    kap = var.par.values[j,'omega'],\n"
         "                                                                    n.proj = length(proj.idx),\n"
         "                                                                    p1 = meta$mcmc.options$dl.p1, \n"
         "                                                                    p2 = meta$mcmc.options$dl.p2, \n"
         "                                                                    const.var = meta$constant.variance,\n"
         "                                                                    traj = j, pred.env = pred.env))\n"
         "            }\n",
         "            # lifexR: the loop over the draws (traj.fun for j in 1:nr_simu) is one call to\n"
         "            # lifex, which draws the trajectories in bayesLife's order\n"
         "            trajectories[1,] <- all.e0[this.T_end]                                   # lifexR\n"
         "            if(nmissing == 0 && this.Tc_end > le0.matrix) { # use observed data on projection spots\n"
         "                trajectories[2:(lall.e0 - le0.matrix+1),]<- all.e0[(le0.matrix+1):lall.e0] # lifexR\n"
         "                proj.idx <- (lall.e0 - le0.matrix + 2):(this.nr_project+1)\n"
         "                last.val.idx <- lall.e0\n"
         "            } else {\n"
         "                proj.idx <- 2:(this.nr_project+1)\n"
         "                last.val.idx <- this.T_end\n"
         "            }\n"
         "            trajectories[proj.idx, ] <- .lx_trajectories(lx.rng, country, country.obj, # lifexR\n"
         "                                          cs.par.values, var.par.values[,'omega'],     # lifexR\n"
         "                                          nr_simu, all.e0[last.val.idx],               # lifexR\n"
         "                                          length(proj.idx), meta)                      # lifexR\n"),
    ],
    "e0.jmale.estimate": [
        ("\t\t\t\t\t\t\t\tmy.e0.file=NULL, my.locations.file=NULL, verbose=FALSE) {\n",
         "\t\t\t\t\t\t\t\tmy.e0.file=NULL, my.locations.file=NULL, verbose=FALSE) {\n"
         + ENGINE.format(f="e0.jmale.estimate")
         + "    lx.why <- .lx_jmale_estimate_unported(estDof.eq1, start.eq1, constant.gap.eq2)  # lifexR\n"
           "    if (!is.null(lx.why))                                                         # lifexR\n"
           "        return(.lx_bayesLife(\"e0.jmale.estimate\", match.call(), parent.frame(), lx.why)) # lifexR\n"
           "    .lx_check_annual(mcmc.set$meta, \"e0.jmale.estimate\")                           # lifexR\n"),
        ("\tfirst.year <- max(1953, as.integer(rownames(e0f.data)[1])) # in case start.year is later than 1953\n"
         "\tif(first.year > 1953)\n",
         "\tfirst.year <- max(.lx_gap_ref_year(), as.integer(rownames(e0f.data)[1])) # lifexR: fix gap_ref_year (bayesLife: 1953)\n"
         "\tif(first.year > .lx_gap_ref_year())                                            # lifexR\n"),
        ("\tfit.eq1 <- tlm(G ~ ., data = data.eq1, estDof = estDof.eq1, start = start.eq1)\n"
         "\tif(verbose) {\n"
         "\t    cat('\\n\\nUsing', nrow(data.eq1), 'data points for equation 1.\\n\\n')\n"
         "\t    print(summary(fit.eq1))\n"
         "\t}\n",
         "\tdata.eq1 <- .lx_gap_drop_e0d75(data.eq1)                     # lifexR: fix gap_min_e0d75\n"
         "\tfit.eq1 <- .lx_tlm(G ~ ., data = data.eq1, start = start.eq1)  # lifexR: hett's tlm, in lifex\n"
         "\tif(verbose) {\n"
         "\t    cat('\\n\\nUsing', nrow(data.eq1), 'data points for equation 1.\\n\\n')\n"
         "\t    .lx_print_tlm(fit.eq1)                                    # lifexR: lifex's fit, not hett's object\n"
         "\t}\n"),
        ("\t\terrsd.eq2 <- sqrt(mean((data.eq2$G - data.eq2$Gprev)^2))\n",
         "\t\terrsd.eq2 <- sqrt(mean((data.eq2$G - data.eq2$Gprev)^2))\n"
         "\t\terrsd.eq2 <- .lx_gap_eq2_sigma(errsd.eq2)                 # lifexR: fix gap_eq2_sigma_fallback\n"),
        ("\treturn(list(eq1 = list(coefficients=fit.eq1$loc.fit$coefficients, \n",
         "\treturn(list(eq1 = list(coefficients=.lx_gap_coef(fit.eq1$loc.fit$coefficients), # lifexR\n"),
    ],
    "e0.jmale.predict": [
        ("\t\t\t\t\t\t\t\tsave.as.ascii=1000, resample.outrange = TRUE, verbose=TRUE, ...) {\n",
         "\t\t\t\t\t\t\t\tsave.as.ascii=1000, resample.outrange = TRUE, verbose=TRUE, ...) {\n"
         + ENGINE.format(f="e0.jmale.predict")),
        ("\tif (meta$sex != 'F') stop('The prediction object must be a result of FEMALE projections.')\n",
         "\tif (meta$sex != 'F') stop('The prediction object must be a result of FEMALE projections.')\n"
         "    .lx_check_annual(meta, \"e0.jmale.predict\")                                      # lifexR\n"
         "    lx.cfg <- .lx_enter(\"e0.jmale.predict\")                                          # lifexR\n"
         "    on.exit(.lx_leave(lx.cfg), add = TRUE)                                          # lifexR\n"),
        ("\tdo.write.e0.projection.summary(get.e0.jmale.prediction(bayesLife.prediction), output.dir=joint.male$output.directory, sex='M')\n"
         "\tinvisible(bayesLife.prediction)\n",
         "\tdo.write.e0.projection.summary(get.e0.jmale.prediction(bayesLife.prediction), output.dir=joint.male$output.directory, sex='M')\n"
         "\t.lx_record(lx.cfg, e0.pred$output.directory, list(estimates = estimates))     # lifexR\n"
         "\tinvisible(bayesLife.prediction)\n"),
    ],
    ".do.jmale.predict": [
        ("\tunblock.gtk('bDem.e0pred', list(bDem.e0pred.status='predicting joint male'))\n",
         "\t# lifexR: what lifex has not ported runs bayesLife's own code\n"
         "\tlx.why <- .lx_jmale_predict_unported(adj.factors, resample.outrange, joint.male$fit) # lifexR\n"
         "\tif (!is.null(lx.why)) {                                                         # lifexR\n"
         "\t\tmessage(\"lifexR: \", lx.why)                                                 # lifexR\n"
         "\t\treturn(asNamespace(\"bayesLife\")$.do.jmale.predict(e0.pred, joint.male, countries, gap.lim, # lifexR\n"
         "\t\t\teq2.age.start = eq2.age.start, adj.factors = adj.factors, verbose = verbose, # lifexR\n"
         "\t\t\tsupress.warnings = supress.warnings, resample.outrange = resample.outrange)) # lifexR\n"
         "\t}                                                                               # lifexR\n"
         "\tlx.rng <- .lx_rng_session()  # lifexR: lifex's seed for this prediction, or R's generator\n"
         "\tunblock.gtk('bDem.e0pred', list(bDem.e0pred.status='predicting joint male'))\n"),
        ("\tif(!is.null(adj.factors)) \n"
         "\t    W[1:length(adj.factors)] <- adj.factors\n",
         "\tif(!is.null(adj.factors)) \n"
         "\t    W[1:length(adj.factors)] <- adj.factors\n"
         "\tW <- .lx_male_weights(W, nrow(e0m.data))  # lifexR: fix impute_male_beyond_projection\n"),
        ("\t\tfirst.year <- max(1953, as.integer(rownames(e0f.data[!is.na(e0f.data[,icountry]),, drop = FALSE])[1]))\n"
         "\t\tif(first.year > 1953 && !supress.warnings)\n",
         "\t\tfirst.year <- max(.lx_gap_ref_year(), as.integer(rownames(e0f.data[!is.na(e0f.data[,icountry]),, drop = FALSE])[1])) # lifexR: fix gap_ref_year\n"
         "\t\tif(first.year > .lx_gap_ref_year() && !supress.warnings)                     # lifexR\n"),
        ("\t\tfor (itraj in 1:dim(trajectoriesF)[2]) {\n"
         "\t\t\tMtraj[1,itraj] <- e0m.data[last.obs.index,icountry]\n"
         "\t\t\tMtraj[2:nrow(Mtraj),itraj] <- predict.one.trajectory(G1, trajectoriesF[2:nrow(trajectoriesF),itraj])\n"
         "\t\t}\n",
         "\t\t# lifexR: where the gap the trajectories start from is NA (more male years filled than\n"
         "\t\t# projected), bayesLife's first step of the first trajectory, which stops as bayesLife does\n"
         "\t\tif (is.na(G1)) predict.one.trajectory(G1, trajectoriesF[2, 1])                  # lifexR\n"
         "\t\t# lifexR: the loop over the trajectories (predict.one.trajectory for each) is one call\n"
         "\t\t# to lifex, which draws the gaps in bayesLife's order\n"
         "\t\tMtraj[1,] <- e0m.data[last.obs.index,icountry]                                 # lifexR\n"
         "\t\tMtraj[2:nrow(Mtraj),] <- .lx_male_trajectories(lx.rng, icountry, G1,          # lifexR\n"
         "\t\t\ttrajectoriesF[2:nrow(trajectoriesF), , drop = FALSE],                     # lifexR\n"
         "\t\t\te0f.data[first.year,icountry], estimates, gap.lim, maxe0)                  # lifexR\n"),
    ],
}


def strip_code(line):
    """The line without strings and comments, for counting braces."""
    out, quote, i = [], None, 0
    while i < len(line):
        ch = line[i]
        if quote:
            if ch == "\\":
                i += 2
                continue
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == "#":
            break
        else:
            out.append(ch)
        i += 1
    return "".join(out)


def extract(text, name):
    lines = text.splitlines(keepends=True)
    heads = [i for i, l in enumerate(lines) if l.startswith(name + " <- function")]
    if len(heads) != 1:
        sys.exit(f"{name}: found {len(heads)} definitions")
    depth, started = 0, False
    for j in range(heads[0], len(lines)):
        code = strip_code(lines[j])
        depth += code.count("{") - code.count("}")
        started = started or "{" in code
        if started and depth == 0:
            return "".join(lines[heads[0] : j + 1])
    sys.exit(f"{name}: no end")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    src = Path(sys.argv[1])
    desc = (src / "DESCRIPTION").read_text(encoding="utf-8")
    if "Version: 5.3-1" not in desc:
        sys.exit("not bayesLife 5.3-1's source")
    out = [
        "# Functions of bayesLife 5.3-1 that lifexR copies, so that their loops run in lifex.\n",
        "#\n",
        "# Copied from bayesLife 5.3-1 (Hana Sevcikova, Adrian Raftery and Jennifer Chunn; GPL-3;\n",
        "# https://CRAN.R-project.org/package=bayesLife), verbatim but for the lines marked '# lifexR'.\n",
        "# Written by tools/copy_bayesLife.py; do not edit by hand.  The copies run in an environment\n",
        "# whose parent is bayesLife's namespace (R/zzz.R): they call bayesLife's internal functions\n",
        "# under their own names, and each other where bayesLife's code calls one of them.\n",
    ]
    for file, name in COPIES:
        text = (src / file).read_text(encoding="utf-8")
        body = extract(text, name)
        for old, new in EDITS.get(name, []):
            n = body.count(old)
            if n != 1:
                sys.exit(f"{name}: an edit matches {n} times:\n{old}")
            body = body.replace(old, new)
        out.append(f"\n# bayesLife 5.3-1, {file}\n")
        out.append(body)
    Path("R/bayesLife-copies.R").write_text("".join(out), encoding="utf-8")
    print("wrote R/bayesLife-copies.R:", len(COPIES), "functions")


if __name__ == "__main__":
    main()

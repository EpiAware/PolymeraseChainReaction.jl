# Compile the README's first calls when the package is precompiled, so they
# run quickly the first time.
@setup_workload begin
    concentrations = [5.0, 100.0]
    @compile_workload begin
        positives = digital_pcr.(concentrations, 20_000; volume = 0.00085)
        counts = rand.(positives)
        sum(logpdf.(positives, counts))
        cts = standard_curve.(concentrations; intercept = 38.0, sd = 0.3)
        sum(logpdf.(cts, rand.(cts)))
        seen = measured_concentration.(concentrations, 10.0; cv = 0.3)
        samples = rand.(seen)
        sum(logpdf.(seen, samples))
    end
end

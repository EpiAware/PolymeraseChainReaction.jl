# Compile the README's first calls when the package is precompiled, so they
# run quickly the first time.
@setup_workload begin
    concentrations = [5.0, 100.0]
    @compile_workload begin
        positives = digital_pcr.(
            concentrations; partitions = 20_000, volume = 0.00085
        )
        counts = rand.(positives)
        sum(logpdf.(positives, counts))
    end
end

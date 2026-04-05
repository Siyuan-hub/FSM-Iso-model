using CSV, DataFrames, Dates, Statistics

# -------- paths --------
infile  = "C:/Users/siywang24/OneDrive - University of Oulu and Oamk/Desktop/First step/FSM.jl-main/runoffpeak.csv"
outfile = "runoffpeak_with_epsilon_daily.csv"

# -------- column names (edit if yours differ) --------
yearcol  = :year
monthcol = :month
daycol   = :day
hourcol  = :hour
qcol     = :runoffpeak

# -------- ε function (permil, ‰) --------
epsilon(rp::Real) = 2.57 * rp^0.33 * exp(-0.096 * rp) + 0.091
epsilon_safe(rp) = (rp === missing || !isfinite(rp) || rp < 0) ? missing : epsilon(rp)

# -------- read & prep --------
df = CSV.read(infile, DataFrame)
df.:Date = Date.(df[!, yearcol], df[!, monthcol], df[!, daycol])   # daily key
df.:epsilon_permil = epsilon_safe.(df[!, qcol])                     # hourly ε (‰)

# -------- daily aggregation --------
g = groupby(df, :Date)

daily = combine(
    g,
    :epsilon_permil => (x -> mean(skipmissing(x))) => :epsilon_daily_mean,  # simple daily mean ε (‰)
    :epsilon_permil => (x -> count(!ismissing, x)) => :n_hours,             # count of hourly values used

    # OPTIONAL: runoff-weighted daily ε (‰) — uncomment to enable
    # [:epsilon_permil, qcol] => ((e, q) -> begin
    #     mask = .!ismissing.(e) .& .!ismissing.(q)
    #     if any(mask)
    #         ev = e[mask]; qv = q[mask]
    #         sw = sum(qv)
    #         sw == 0 ? missing : sum(ev .* qv) / sw
    #     else
    #         missing
    #     end
    # end) => :epsilon_daily_weighted
)

CSV.write(outfile, daily)

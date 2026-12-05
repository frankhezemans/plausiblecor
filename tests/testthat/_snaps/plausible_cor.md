# returns full output with expected S3 methods

    Code
      out
    Output
      <plausible_cor object>
       Parameter: caution_effect_speed
       Covariate: striatum
       Correlation method: pearson
       Alternative hypothesis: two.sided
       Number of MCMC samples: 6000
       Number of valid posterior density functions: 6000
       Example r values:  -0.237, -0.551, -0.515, -0.227, -0.288, ...
      
      # A tibble: 6,000 x 5
         .draw      r     n     k posterior_updf
         <int>  <dbl> <int> <int> <list>        
       1     1 -0.237    19     0 <fn>          
       2     2 -0.551    19     0 <fn>          
       3     3 -0.515    19     0 <fn>          
       4     4 -0.227    19     0 <fn>          
       5     5 -0.288    19     0 <fn>          
       6     6 -0.322    19     0 <fn>          
       7     7 -0.480    19     0 <fn>          
       8     8 -0.357    19     0 <fn>          
       9     9 -0.297    19     0 <fn>          
      10    10 -0.526    19     0 <fn>          
      # i 5,990 more rows

---

    Code
      print(out)
    Output
      <plausible_cor object>
       Parameter: caution_effect_speed
       Covariate: striatum
       Correlation method: pearson
       Alternative hypothesis: two.sided
       Number of MCMC samples: 6000
       Number of valid posterior density functions: 6000
       Example r values:  -0.237, -0.551, -0.515, -0.227, -0.288, ...
      
      # A tibble: 6,000 x 5
         .draw      r     n     k posterior_updf
         <int>  <dbl> <int> <int> <list>        
       1     1 -0.237    19     0 <fn>          
       2     2 -0.551    19     0 <fn>          
       3     3 -0.515    19     0 <fn>          
       4     4 -0.227    19     0 <fn>          
       5     5 -0.288    19     0 <fn>          
       6     6 -0.322    19     0 <fn>          
       7     7 -0.480    19     0 <fn>          
       8     8 -0.357    19     0 <fn>          
       9     9 -0.297    19     0 <fn>          
      10    10 -0.526    19     0 <fn>          
      # i 5,990 more rows

---

    Code
      summary_out
    Output
      <summary.plausible_cor object>
       Parameter: caution_effect_speed
       Covariate: striatum
       Correlation method: pearson
       Alternative hypothesis: two.sided
      
      Summary of plausible correlation estimates:
      # A tibble: 2 x 5
        type         mean  lower  upper p_dir
        <fct>       <dbl>  <dbl>  <dbl> <dbl>
      1 sample     -0.310 -0.520 -0.102 0.997
      2 population -0.263 -0.679  0.177 0.871

---

    Code
      print(summary_out)
    Output
      <summary.plausible_cor object>
       Parameter: caution_effect_speed
       Covariate: striatum
       Correlation method: pearson
       Alternative hypothesis: two.sided
      
      Summary of plausible correlation estimates:
      # A tibble: 2 x 5
        type         mean  lower  upper p_dir
        <fct>       <dbl>  <dbl>  <dbl> <dbl>
      1 sample     -0.310 -0.520 -0.102 0.997
      2 population -0.263 -0.679  0.177 0.871


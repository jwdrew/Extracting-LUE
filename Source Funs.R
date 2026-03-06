# Source Funs.R
# R functions to calculate seasonal transition dates from NEE, PAR, and soil T
# Kenneth R. Smith and David R. Bowling
# School of Biological Sciences
# University of Utah
# January 27, 2024
# contact: david.bowling@utah.edu
# please cite the JGR-Biogeosciences paper if you use this script

###+ GPP1800_Wrapped
###+ Wrapper function that reads in a time series dataframe of PAR and NEE, and returns seasonal transition dates based on a moving window light response.
GPP1800_Wrapped <- function(dat, PAR_col, flux_col, POSIX_col, window, db_site = "XXX_XX-xxx",
                            cutoff_threshold, center_DoY, buffer_days, pad_days,
                            plot_export_path=NULL, df_export_path=NULL) {

  MAIN_LIST <- list()


  # Part 1. Setup and directory handling ------------------------------------

  if (!is.null(df_export_path)) {
    # If outpath and main directory are supplied, the user can choose where they will be exported to
    if (!dir.exists(df_export_path)) {
      message(paste('Warning! No file export directory exists!'))
      x <- askYesNo(paste("Would you like to create a new directory in: \n",df_export_path))
      if (x) {
        dir.create(file.path(paste0(df_export_path, "GPP1800_method/1_Site-specific flux CritDates/")), showWarnings = FALSE, recursive = TRUE)
        dir.create(file.path(paste0(df_export_path, "GPP1800_method/2_Site-specific model parameters/")), showWarnings = FALSE, recursive = TRUE)
        dir.create(file.path(paste0(df_export_path, "GPP1800_method/3_Site-specific double logistic fit data/")), showWarnings = FALSE, recursive = TRUE)
      }
    } else {
      dir.create(file.path(paste0(df_export_path, "GPP1800_method/1_Site-specific flux CritDates/")), showWarnings = FALSE, recursive = TRUE)
      dir.create(file.path(paste0(df_export_path, "GPP1800_method/2_Site-specific model parameters/")), showWarnings = FALSE, recursive = TRUE)
      dir.create(file.path(paste0(df_export_path, "GPP1800_method/3_Site-specific double logistic fit data/")), showWarnings = FALSE, recursive = TRUE)
    }
  }




  if (!is.null(plot_export_path)) {
    # If outpath and main directory are supplied, the user can choose where they will be exported to
    if (!dir.exists(plot_export_path)) {
      message(paste('Warning! No plot export directory exists!'))
      x <- askYesNo(paste("Would you like to create a new directory in: \n",plot_export_path))
      if (x) {
        dir.create(file.path(paste0(plot_export_path, "GPP1800_method/1_diagnostic plots by site/")), showWarnings = FALSE, recursive = TRUE)
        dir.create(file.path(paste0(plot_export_path, "GPP1800_method/2_GPP1800 transition dates_faceted_byYear/")), showWarnings = FALSE, recursive = TRUE)
      }
    } else {
      dir.create(file.path(paste0(plot_export_path, "GPP1800_method/1_diagnostic plots by site/")), showWarnings = FALSE, recursive = TRUE)
      dir.create(file.path(paste0(plot_export_path, "GPP1800_method/2_GPP1800 transition dates_faceted_byYear/")), showWarnings = FALSE, recursive = TRUE)
    }
  }



  ###+ Reshape dataframe
  dat0 <- dat %>%
    dplyr::select(any_of(c(POSIX_col, PAR_col, flux_col)), everything()) %>%
    rename(PAR = .env$PAR_col,
           NEE = .env$flux_col,
           date = .env$POSIX_col) %>%
    mutate(date = as.Date(date),
           Year = lubridate::year(date),
           DoY = lubridate::yday(date), .after="date")

  # Determine which years you have available for this data record, as well as the start and end of the record
  years_of_record <- sort(unique(dat0$Year))
  start_year <- years_of_record[1]
  end_year <- tail(years_of_record,1)




  ###+ Set up custom functions
  ##+ fit_DBL_LOGISTIC: Double logistic model from Yang and Noormets (2021), editted by John Zobitz
  fit_DBL_LOGISTIC <- function(x, f0, a1, b1, t1, c1, a2, b2, t2, c2) {
    f0 + (a1/(1+exp(-b1*(x-t1)))^c1) - (a2/(1+exp(-b2*(x-t2)))^c2)
  }

  ##+ fit_SGL_LOGISTIC: Single logistic model from Yang and Noormets (2021), editted by John Zobitz
  fit_SGL_LOGISTIC <- function(x, f0, a1, b1, t1, c1) {
    f0 + (a1/(1+exp(-b1*(x-t1)))^c1)
  }

  ##+ LightResponseFun: Function to calculate light response coefficients given a vector of NEE and PAR
  LightResponseFun <- function(dat, PAR_col, flux_col) {
    # arguments
    # PAR_col
    # flux_col

    # -------------- beginning of NEE analysis -------------------- #
    PAR <- dat[,colnames(dat) %in% PAR_col]
    NEE <- dat[,colnames(dat) %in% flux_col]

    # omit all 3 variables if one is NA
    test <- is.na(PAR)|is.na(NEE)
    PAR[test] <- NA
    NEE[test] <- NA


    # assign x and y for NEE curve fitting
    x <- PAR
    y <- NEE

    # Calculate the total number of NEE observations in the interval
    n_NEE_tot <- sum(!is.na(y))

    # omit night data for GPP analysis (PPFD x < 5)
    test <- x < 5

    if (sum(na.omit(test)) != 0) {
      Reco_NEE <- mean(y[test], na.rm = TRUE)
    } else {
      Reco_NEE <- 0
    }


    x <- x[!test]
    y <- -1*(y[!test] - Reco_NEE)

    # Calculate the remaining number of NEE observations in the interval (as well as the number omitted)
    n_NEE_included <- sum(!is.na(y))
    n_NEE_omitted <- n_NEE_tot - n_NEE_included

    test_for_complete <- !is.na(x) & !is.na(y)
    x <- x[test_for_complete]
    y <- y[test_for_complete]

    # nls fit parameters for NEE
    # nonlinear least squares model
    nls_formula <- formula(y ~ (a*x)/(1 + b*x))   # non-linear least squares model
    nls_mod <- NA
    suppressWarnings(try(nls_mod <- nls(nls_formula, start = c(a=1, b=1)), silent = TRUE)) # linear model of y as a function of x (Note: the '-1' suppresses the intercept term)

    if (is.list(nls_mod)) {
      sum.nls <- summary(nls_mod) # provides summary of model fit

      # nls fit parameters for NEE (2 fit coeffs)
      a_nls_NEE <- sum.nls$coefficients[1]              # a parameter
      b_nls_NEE <- sum.nls$coefficients[2]              # b parameter
      SSE_nls_NEE <- sum((y - predict(nls_mod))^2)          # sum of squares due to error
      SST_nls_NEE <- sum((y - mean(y))^2)               # sum of squares about the mean
      R2_nls_NEE <- 1 - SSE_nls_NEE/SST_nls_NEE                 # R2
      adj.R2_nls_NEE <- 1 - (SSE_nls_NEE*(length(y) - 1))/(SST_nls_NEE * df.residual(nls_mod))  # adjusted R2
      RMSE_nls_NEE <- sum.nls$sigma                     # root mean square error

    } else {
      sum.nls <- NA; a_nls_NEE <- NA; b_nls_NEE <- NA;    SSE_nls_NEE <- NA;  SST_nls_NEE <- NA;  R2_nls_NEE <- NA; adj.R2_nls_NEE <- NA; RMSE_nls_NEE <- NA
    }

    # nls fit parameters for NEE (fixed b coeff)
    # nonlinear least squares model (modified for constant b parameter)
    nls_formula_fixed <- formula(y ~ (a*x)/(1 + 0.002*x))   # non-linear least squares model
    nls_mod_fixed <- NA
    suppressWarnings(try(nls_mod_fixed <- nls(nls_formula_fixed, start = c(a=1)), silent = TRUE))

    if (is.list(nls_mod_fixed)) {
      sum.nls_fixed <- summary(nls_mod_fixed) # provides summary of model fit

      # nls fit parameters for NEE (fixed b coeff)
      a_nls_fixed_NEE <- sum.nls_fixed$coefficients[1]        # a parameter
      b_nls_fixed_NEE <- 0.002                                # fixed b parameter
      SSE_nls_fixed_NEE <- sum((y - predict(nls_mod_fixed))^2)    # sum of squares due to error
      SST_nls_fixed_NEE <- sum((y - mean(y))^2)               # sum of squares about the mean
      R2_nls_fixed_NEE <- 1 - SSE_nls_fixed_NEE/SST_nls_fixed_NEE     # R2
      adj.R2_nls_fixed_NEE <- 1 - (SSE_nls_fixed_NEE*(length(y) - 1))/(SST_nls_fixed_NEE * df.residual(nls_mod_fixed))  # adjusted R2
      RMSE_nls_fixed_NEE <- sum.nls_fixed$sigma               # root mean square error

    } else {
      sum.nls_fixed <- NA; a_nls_fixed_NEE <- NA; b_nls_fixed_NEE <- NA;    SSE_nls_fixed_NEE <- NA;  SST_nls_fixed_NEE <- NA;  R2_nls_fixed_NEE <- NA; adj.R2_nls_fixed_NEE <- NA; RMSE_nls_fixed_NEE <- NA
    }

    # -------------- end of NEE analysis -------------------- #

    # summary information is returned, including the information on each line below
    #            1) linear fit for NEE (line 1 below)
    #            2) nonlinear fit for NEE with a,b (line 2 below)
    #            3) nonlinear fit for NEE with fixed b (line 3 below)
    summary <- as.numeric(c(n_NEE_tot, n_NEE_included,
                            a_nls_NEE, b_nls_NEE, R2_nls_NEE, adj.R2_nls_NEE, RMSE_nls_NEE,
                            a_nls_fixed_NEE, b_nls_fixed_NEE, R2_nls_fixed_NEE, adj.R2_nls_fixed_NEE, RMSE_nls_fixed_NEE))
    names(summary) <- c("n_NEE_tot", "n_NEE_included",
                        "a_nls_NEE", "b_nls_NEE", "R2_nls_NEE", "adj.R2_nls_NEE", "RMSE_nls_NEE",
                        "a_nls_fixed_NEE", "b_nls_fixed_NEE", "R2_nls_fixed_NEE", "adj.R2_nls_fixed_NEE", "RMSE_nls_fixed_NEE")
    return(summary)
  } # end LightResponseFun

  ##+ theme_pheno: Function to set custom plotting themes
  theme_pheno <- function() {
    theme(
      plot.title = element_text(color="black", hjust = 0.5, size=14, face="bold"),
      plot.subtitle = element_text(color="black", hjust = 0.5, size=12),
      axis.line=element_line(size=0.75),
      axis.title.x=element_text(size=14,color="black"),
      axis.text.x=element_text(size=12,color="black"),
      axis.title.y=element_text(size=14,color="black"),
      axis.text.y=element_text(size=12,color="black"),
      legend.title=element_text(size=11,color="black"),
      legend.title.align = 0.5,
      legend.text=element_text(size=10,color="black"),
      legend.background=element_blank(),
      legend.key=element_blank(),
      legend.key.size=unit(1,"lines"),
      panel.grid.major = element_line(linetype = "dotted", color = "gray"),
      panel.grid.minor=element_blank(),
      panel.background=element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = 12, face = "bold"),
      strip.placement = "outside"
    )
  } # end theme_pheno

  ##+ DblLogisticFun_GPP1800: Function that fits a double logistic curve to annual datasets of GPP1800 and extracts transition dates
  DblLogisticFun_GPP1800 <- function(dat, yvar, yvar_units, DoY_col, title, cutoff_threshold, silence=T,  pad_days, center_DoY) {
    # +. Fit double logistic model
    param_names <- c("f0","a1","b1","c1","t1","a2","b2","c2","t2")
    empty_param_df <- data.frame(term=param_names, estimate=as.numeric(NA), model=NA, dataset=NA)

    # Set up progress bar
    if (!silence) { pb <- txtProgressBar(min = 0, max = 8, initial = 0, style = 3) }

    df <- dat %>% dplyr::select(all_of(c(DoY_col, yvar)))

    colnames(df)[colnames(df) %in% yvar] <- "response"
    colnames(df)[colnames(df) %in% DoY_col] <- "DoY_actual"


    if (nrow(df)==0) {
      message('\n  ',"Warning! No ", yvar," data to analyze!");  return(df)
    }

    loop_routine <- c("fit1_firstpass", "fit2_spring", "fit3_fall")
    list_data <- list()
    list_plots <- list()
    export_list <- list()

    export_list$dat <- as_tibble(df)


    # fit1_firstpass
    # message('  ',"Running model 1...")
    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,1) }
    current_routine <- loop_routine[1]

    range_x_actual <- c(center_DoY - (366/2) - buffer_days-20, center_DoY + (366/2) + buffer_days+20)
    # range_x_actual <- range(df$DoY_actual,na.rm=T)
    range_y_actual <- range(df$response,na.rm=T)

    if (range_x_actual[1] > 0) range_x_actual[1] <- -10


    # plot 1
    p1a <- df %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +  geom_hline(yintercept = 0, color="gray70") +
      geom_point(aes(y = response), size= 0.9, color="gray60") +
      labs(title=title, subtitle=paste0(yvar, " data"), x="DoY", y=yvar_units) +
      coord_cartesian(x=range_x_actual,y=range_y_actual)

    list_plots[[current_routine]]$p1a <- p1a

    range_y <- quantile(df$response, probs= c(0.05,0.95), na.rm = T)
    f0_0 <- range_y[["5%"]]
    a1_0 <-  range_y[["95%"]] -  range_y[["5%"]]
    a2_0 <- a1_0


    # Fit a double logistic model to your response var, using some basic starting values
    # Set f0 to the lower 5% quantile of your response var (this should be the value of your response var during the dormant season, ie our baseline)
    # Set a1 and a2 to the distance between the upper 95% quantile and the lower 5% quantile (rannge in data that dictates how high the peak should go)

    # First set your model results to NA (helps to catch errors)
    mod1_summary <- NA
    suppressWarnings(try(mod1_summary<-minpack.lm::nlsLM(response ~ fit_DBL_LOGISTIC(x=DoY_actual, f0, a1, b1, t1=110, c1, a2, b2, t2=220, c2),
                                                         start=list( f0=f0_0, a1=a1_0, b1=0.1, c1=5, a2=a2_0, b2=0.1, c2=1),
                                                         data = df, model = TRUE), silent = TRUE))

    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,2) }
    # if model failed here, stop the whole routine
    if (!is.list(mod1_summary)) {
      message('')
      message('  ',"Warning! Model 1 failed!")
      export_list$plots <- list_plots
      return(export_list)
    }

    # Return fitted values, residuals, n, mean of observed (then copy vector)
    mod1_observed <- df$response %>% na.omit()
    mod1_predicted <- predict(mod1_summary)
    mod1_resid <- resid(mod1_summary)
    mod1_n <- length(mod1_observed)
    mod1_mean_y <- mean(mod1_observed)


    # Return model summary stats
    mod1_R2 <- (sum((mod1_observed - mod1_mean_y)^2) - sum(mod1_resid^2))/sum((mod1_observed - mod1_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
    mod1_RMSE <- sqrt((sum(mod1_resid^2))/mod1_n)
    mod1_BIAS <- mean(mod1_resid)
    mod1_AI <- 100 - 100*(sum(mod1_resid^2) / sum((abs(mod1_predicted - mod1_mean_y) + abs(mod1_observed - mod1_mean_y))^2))
    # mod1_AIC <- broomExtra::glance(mod1_summary)$AIC
    mod1_AIC <- broom::glance(mod1_summary)$AIC


    # Return model parameters
    mod1_params <- #broomExtra::tidy(mod1_summary) %>%
      broom::tidy(mod1_summary) %>%
      dplyr::select(term, estimate) %>%
      tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
      dplyr::mutate(t1 = 110, .after = "b1") %>%
      dplyr::mutate(t2 = 220, .after = "b2") %>%
      dplyr::mutate(n= mod1_n, R2 = mod1_R2, RMSE = mod1_RMSE, BIAS = mod1_BIAS, AI = mod1_AI, AIC = mod1_AIC, model = current_routine)


    df_fitted <- cbind(df, ".fitted" = predict(mod1_summary), ".resid" = resid(mod1_summary))

    seq_DoY_actual <- seq(min(df_fitted$DoY_actual, na.rm=T), max(df_fitted$DoY_actual, na.rm=T), 1)
    seq_.fitted <- fit_DBL_LOGISTIC(x = seq_DoY_actual, f0=mod1_params$f0, a1=mod1_params$a1, b1=mod1_params$b1, t1=mod1_params$t1, c1=mod1_params$c1,
                                    a2=mod1_params$a2, b2=mod1_params$b2, t2=mod1_params$t2, c2=mod1_params$c2)


    df_smooth <- data.frame(cbind("DoY_actual" = seq_DoY_actual, ".fitted" = seq_.fitted))

    # plot 1b
    p1b <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_hline(yintercept = 0, color="gray70") +
      geom_point(aes(y=response),size=0.9, color="gray60") +
      geom_line(data = df_smooth, aes(y=.fitted),size=1,color=fitted_double_log_line_color) +
      labs(title=title, subtitle="1st fit using fixed `t`", x="DoY", y=yvar_units) +
      coord_cartesian(x=range_x_actual,y=range_y_actual)

    list_plots[[current_routine]]$p1b <- p1b




    # Now redo this fit, but provide allow t1 and t2 to be parameterized
    # First set your model results to NA (helps to catch errors)
    # f0_fixed <- mod1_params$f0

    mod1_summary <- NA
    suppressWarnings(try(mod1_summary<-minpack.lm::nlsLM(response ~ fit_DBL_LOGISTIC(x=DoY_actual, f0=f0_0, a1=a1_0, b1, t1, c1, a2=a2_0, b2, t2, c2),
                                                         start=list(b1=mod1_params$b1, t1=mod1_params$t1, c1=mod1_params$c1,
                                                                    b2=mod1_params$b2, t2=mod1_params$t2, c2=mod1_params$c2),
                                                         data = df, model = TRUE), silent = TRUE))

    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,3) }
    # if model failed here, stop the whole routine
    if (!is.list(mod1_summary)) {
      message('')
      message('  ',"Warning! Model 1 failed!")
      export_list$plots <- list_plots
      return(export_list)
    }

    # Return fitted values, residuals, n, mean of observed (then copy vector)
    mod1_observed <- df$response %>% na.omit()
    mod1_predicted <- predict(mod1_summary)
    mod1_resid <- resid(mod1_summary)
    mod1_n <- length(mod1_observed)
    mod1_mean_y <- mean(mod1_observed)


    # Return model summary stats
    mod1_R2 <- (sum((mod1_observed - mod1_mean_y)^2) - sum(mod1_resid^2))/sum((mod1_observed - mod1_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
    mod1_RMSE <- sqrt((sum(mod1_resid^2))/mod1_n)
    mod1_BIAS <- mean(mod1_resid)
    mod1_AI <- 100 - 100*(sum(mod1_resid^2) / sum((abs(mod1_predicted - mod1_mean_y) + abs(mod1_observed - mod1_mean_y))^2))
    # mod1_AIC <- broomExtra::glance(mod1_summary)$AIC
    mod1_AIC <- broom::glance(mod1_summary)$AIC

    # Return model parameters
    mod1_params <- #broomExtra::tidy(mod1_summary) %>%
      broom::tidy(mod1_summary) %>%
      dplyr::select(term, estimate) %>%
      tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
      mutate(f0 = f0_0, a1=a1_0, .before=everything()) %>%
      mutate(a2 = a2_0, .before="b2") %>%
      dplyr::mutate(n= mod1_n, R2 = mod1_R2, RMSE = mod1_RMSE, BIAS = mod1_BIAS, AI = mod1_AI, AIC = mod1_AIC, model = current_routine)


    df_fitted <- cbind(df, ".fitted" = predict(mod1_summary), ".resid" = resid(mod1_summary))

    seq_DoY_actual <- seq(min(df_fitted$DoY_actual, na.rm=T), max(df_fitted$DoY_actual, na.rm=T), 1)
    seq_.fitted <- fit_DBL_LOGISTIC(x = seq_DoY_actual, f0=mod1_params$f0, a1=mod1_params$a1, b1=mod1_params$b1, t1=mod1_params$t1, c1=mod1_params$c1,
                                    a2=mod1_params$a2, b2=mod1_params$b2, t2=mod1_params$t2, c2=mod1_params$c2)


    df_smooth <- data.frame(cbind("DoY_actual" = seq_DoY_actual, ".fitted" = seq_.fitted))

    # plot 1c
    p1c <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_hline(yintercept = 0, color="gray70") +
      geom_point(aes(y=response),size=0.9, color="gray60") +
      geom_line(data = df_smooth, aes(y=.fitted),size=1,color=fitted_double_log_line_color) +
      labs(title=title, subtitle="Redo 1st fit using new estimates", x="DoY", y=yvar_units) +
      coord_cartesian(x=range_x_actual,y=range_y_actual)

    list_plots[[current_routine]]$p1c <- p1c

    list_data[[current_routine]]$dat <- as_tibble(df_fitted)
    list_data[[current_routine]]$smoothed <- as_tibble(df_smooth)
    list_data[[current_routine]]$params <- mod1_params


    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,4) }


    # +. Fit spring and fall separately
    peak_fitted <- filter(df_smooth, DoY_actual == center_DoY)

    if (nrow(peak_fitted) > 1) {
      peak_fitted <- peak_fitted[peak_fitted$DoY_actual==floor(median(peak_fitted$DoY_actual)),]
    } else if (nrow(peak_fitted) == 0) {
      message('')
      message('  ',"Warning! Model 1 failed!")
      export_list$plots <- list_plots
      return(export_list)
    }


    p1d <- p1c + geom_vline(xintercept=peak_fitted$DoY_actual) +
      geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
      labs(title=title, subtitle=paste0(pad_days,"-d buffer around DoY ", peak_fitted$DoY_actual), x="DoY", y=yvar_units)

    list_plots[[current_routine]]$p1d <- p1d


    # First let's fit our spring data
    f0_mod1 <- list_data$fit1_firstpass$params$f0
    a1_mod1 <- list_data$fit1_firstpass$params$a1
    b1_mod1 <- list_data$fit1_firstpass$params$b1
    c1_mod1 <- list_data$fit1_firstpass$params$c1
    t1_mod1 <- list_data$fit1_firstpass$params$t1
    a2_mod1 <- list_data$fit1_firstpass$params$a2
    b2_mod1 <- list_data$fit1_firstpass$params$b2
    c2_mod1 <- list_data$fit1_firstpass$params$c2
    t2_mod1 <- list_data$fit1_firstpass$params$t2


    # +. Fit single logistic model for spring
    current_routine <- loop_routine[2]

    df_spring <- filter(df, DoY_actual < peak_fitted$DoY_actual+pad_days)

    mod2_spring_summary <- NA
    suppressWarnings(try(mod2_spring_summary <- minpack.lm::nlsLM(response ~ fit_SGL_LOGISTIC(x=DoY_actual, f0, a1, b1, t1, c1),
                                                                  start=list(f0=f0_mod1, a1=a1_mod1, b1=b1_mod1, t1=t1_mod1, c1=c1_mod1),
                                                                  data = df_spring, model = TRUE), silent = TRUE))

    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,5) }

    # if model succeeds here, keep going
    if (is.list(mod2_spring_summary)) {
      # Return fitted values, residuals, n, mean of observed (then copy vector)
      mod2_spring_observed <- df_spring$response %>% na.omit()
      mod2_spring_predicted <- predict(mod2_spring_summary)
      mod2_spring_resid <- resid(mod2_spring_summary)
      mod2_spring_n <- length(mod2_spring_observed)
      mod2_spring_mean_y <- mean(mod2_spring_observed)

      # Return model summary stats
      mod2_spring_R2 <- (sum((mod2_spring_observed - mod2_spring_mean_y)^2) - sum(mod2_spring_resid^2))/sum((mod2_spring_observed - mod2_spring_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
      mod2_spring_RMSE <- sqrt((sum(mod2_spring_resid^2))/mod2_spring_n)
      mod2_spring_BIAS <- mean(mod2_spring_resid)
      mod2_spring_AI <- 100 - 100*(sum(mod2_spring_resid^2) / sum((abs(mod2_spring_predicted - mod2_spring_mean_y) + abs(mod2_spring_observed - mod2_spring_mean_y))^2))
      # mod2_spring_AIC <- broomExtra::glance(mod2_spring_summary)$AIC
      mod2_spring_AIC <- broom::glance(mod2_spring_summary)$AIC

      # Return model parameters
      mod2_spring_params <- #broomExtra::tidy(mod2_spring_summary) %>%
        broom::tidy(mod2_spring_summary) %>%
        dplyr::select(term, estimate) %>%
        tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
        # dplyr::mutate(t1 = t1_mod1, .after="b1") %>%
        dplyr::mutate(n= mod2_spring_n, R2 = mod2_spring_R2, RMSE = mod2_spring_RMSE,
                      BIAS = mod2_spring_BIAS, AI = mod2_spring_AI, AIC = mod2_spring_AIC, model = current_routine, season = "spring")


      df_spring <- cbind(df_spring, ".fitted" = predict(mod2_spring_summary), ".resid" = resid(mod2_spring_summary))


      seq_DoY_actual_spring <- seq(min(df_spring$DoY_actual, na.rm=T), max(df_spring$DoY_actual, na.rm=T), 1)
      seq_.fitted_spring <- fit_SGL_LOGISTIC(x = seq_DoY_actual_spring,
                                             f0=mod2_spring_params$f0,
                                             a1=mod2_spring_params$a1,
                                             b1=mod2_spring_params$b1,
                                             t1=mod2_spring_params$t1,
                                             c1=mod2_spring_params$c1)


      df_smooth_spring <- data.frame(cbind("DoY_actual" = seq_DoY_actual_spring, ".fitted" = seq_.fitted_spring))

      # plot 2
      p2_spring  <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_hline(yintercept = 0, color="gray70") +
        geom_point(aes(y=response),size=0.9, color="gray60") +
        geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        labs(title=title, subtitle=paste0("single logistic fit to 1st half of year"), x="DoY", y=yvar_units) +
        coord_cartesian(x=range_x_actual,y=range_y_actual)

      list_plots[[current_routine]]$p2_spring <- p2_spring

      list_data[[current_routine]]$dat <- as_tibble(df_spring)
      list_data[[current_routine]]$smoothed <- as_tibble(df_smooth_spring)
      list_data[[current_routine]]$params <- mod2_spring_params



      end_fitted_spring <- tail(df_smooth_spring,1)

      upr_fitted_spring <- max(df_smooth_spring$.fitted)
      lwr_fitted_spring <- min(df_smooth_spring$.fitted)


      df_spring_centered <- df_smooth_spring %>%
        left_join(dplyr::select(df_spring, c(DoY_actual, response)), by="DoY_actual") %>%
        dplyr::mutate(upr = upr_fitted_spring,
                      lwr = lwr_fitted_spring,
                      response_std = (response-lwr)/(upr-lwr),
                      .fitted_ctr_null = (.fitted-lwr)/(upr-lwr))


      StartGPP_thresholds <- data.frame(threshold = cutoff_threshold, .fitted_ctr_null = NA, DoY_actual = NA, lab = NA)

      jj <- 1
      for(jj in seq_along(cutoff_threshold)) {
        current_threshold <- cutoff_threshold[jj]
        StartGPP_thresholds[StartGPP_thresholds$threshold == current_threshold, ".fitted_ctr_null"] <- df_spring_centered %>% arrange(DoY_actual) %>% filter(.fitted_ctr_null >= current_threshold) %>% head(1) %>% pull(.fitted_ctr_null)
        StartGPP_thresholds[StartGPP_thresholds$threshold == current_threshold, "DoY_actual"] <- df_spring_centered %>% arrange(DoY_actual) %>% filter(.fitted_ctr_null >= current_threshold) %>% head(1) %>% pull(DoY_actual)
        StartGPP_thresholds[StartGPP_thresholds$threshold == current_threshold, "lab"] <- paste0("StartGPP.",round(current_threshold*100,1))
      }


      p2_threshold_spring <- df_spring_centered %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_hline(yintercept=c(0,1)) +
        geom_point(aes(y=response_std),size=0.9, color="gray60") +
        geom_line(aes(y=.fitted_ctr_null),size=1,color=fitted_spring_line_color)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        geom_label(data=StartGPP_thresholds, mapping=aes(x=DoY_actual+24, y=.fitted_ctr_null, color = factor(lab),
                                                         label=paste0(round(cutoff_threshold*100,1),"%")), show.legend = F, hjust = 0, size= 2.8) +
        geom_label(data=StartGPP_thresholds, mapping=aes(x=DoY_actual-24, y=.fitted_ctr_null, color = factor(lab),
                                                         label=paste0(lab, ": ",DoY_actual)), show.legend = F, hjust = 1, fontface="bold", size= 2.8, label.size = NA, alpha=0.7) +
        geom_segment(data=StartGPP_thresholds, mapping=aes(x=DoY_actual-20, xend=DoY_actual+20, y=.fitted_ctr_null, yend=.fitted_ctr_null, color = factor(threshold)), linetype="dashed", show.legend = F) +
        geom_point(data= StartGPP_thresholds, aes(x=DoY_actual,y=.fitted_ctr_null, fill=factor(lab)), shape=24, color="white", size =4, show.legend = F) +
        scale_color_manual(name = NULL,values = plotting_colors$color, breaks=plotting_colors$lab) +
        scale_fill_manual(name = NULL,values = plotting_colors$color, breaks=plotting_colors$lab) +
        labs(title=title, subtitle=paste0("StartGPP based on percentage of max ", yvar), x="DoY", y=paste0(yvar," (re-scaled)")) +
        coord_cartesian(x=range_x_actual)


      list_plots[[current_routine]]$p2_threshold_spring <- p2_threshold_spring

      StartGPP_trim <- StartGPP_thresholds %>% dplyr::select(DoY_actual, lab, threshold)

      spring_CriticalDates <- StartGPP_trim %>% arrange(DoY_actual)


      list_data[[current_routine]]$CriticalDates <- spring_CriticalDates


    } else {
      message('')
      message('  ',"Warning - model 2 spring - failed!")
      list_data[[current_routine]]$CriticalDates <- NULL
      # export_list$model_fits <- list_data
      # export_list$plots <- list_plots
      # return(export_list)
    }



    # +. Fit single logistic model for fall
    current_routine <- loop_routine[3]

    df_fall <- filter(df, DoY_actual > peak_fitted$DoY_actual-pad_days)


    mod2_fall_summary <- NA
    suppressWarnings(try(mod2_fall_summary <- minpack.lm::nlsLM(response ~ fit_SGL_LOGISTIC(x=DoY_actual, f0, a1, b1, t1, c1),
                                                                start=list(f0=f0_mod1+a2_mod1, a1=-a2_mod1, b1=b2_mod1, t1=t2_mod1, c1=c2_mod1),
                                                                data = df_fall, model = TRUE), silent = TRUE))
    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,6) }

    # if model succeeds here, keep going
    if (is.list(mod2_fall_summary)) {
      # Return fitted values, residuals, n, mean of observed (then copy vector)
      mod2_fall_observed <- df_fall$response %>% na.omit()
      mod2_fall_predicted <- predict(mod2_fall_summary)
      mod2_fall_resid <- resid(mod2_fall_summary)
      mod2_fall_n <- length(mod2_fall_observed)
      mod2_fall_mean_y <- mean(mod2_fall_observed)

      # Return model summary stats
      mod2_fall_R2 <- (sum((mod2_fall_observed - mod2_fall_mean_y)^2) - sum(mod2_fall_resid^2))/sum((mod2_fall_observed - mod2_fall_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
      mod2_fall_RMSE <- sqrt((sum(mod2_fall_resid^2))/mod2_fall_n)
      mod2_fall_BIAS <- mean(mod2_fall_resid)
      mod2_fall_AI <- 100 - 100*(sum(mod2_fall_resid^2) / sum((abs(mod2_fall_predicted - mod2_fall_mean_y) + abs(mod2_fall_observed - mod2_fall_mean_y))^2))
      # mod2_fall_AIC <- broomExtra::glance(mod2_fall_summary)$AIC
      mod2_fall_AIC <- broom::glance(mod2_fall_summary)$AIC

      # Return model parameters
      mod2_fall_params <- #broomExtra::tidy(mod2_fall_summary) %>%
        broom::tidy(mod2_fall_summary) %>%
        dplyr::select(term, estimate) %>%
        tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
        # dplyr::mutate(t1=t2_mod1, .after="c1") %>%
        dplyr::mutate(n= mod2_fall_n, R2 = mod2_fall_R2, RMSE = mod2_fall_RMSE,
                      BIAS = mod2_fall_BIAS, AI = mod2_fall_AI, AIC = mod2_fall_AIC, model = current_routine, season = "fall")


      df_fall <- cbind(df_fall, ".fitted" = predict(mod2_fall_summary), ".resid" = resid(mod2_fall_summary))


      seq_DoY_actual_fall <- seq(min(df_fall$DoY_actual, na.rm=T), max(df_fall$DoY_actual, na.rm=T), 1)
      seq_.fitted_fall <- fit_SGL_LOGISTIC(x = seq_DoY_actual_fall,
                                           f0=mod2_fall_params$f0,
                                           a1=mod2_fall_params$a1,
                                           b1=mod2_fall_params$b1,
                                           t1=mod2_fall_params$t1,
                                           c1=mod2_fall_params$c1)


      df_smooth_fall <- data.frame(cbind("DoY_actual" = seq_DoY_actual_fall, ".fitted" = seq_.fitted_fall))


      # plot 2
      p2_fall  <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_hline(yintercept = 0, color="gray70") +
        geom_point(aes(y=response),size=0.9, color="gray60") +
        geom_line(data = df_smooth_fall, aes(y=.fitted),size=1,color=fitted_fall_line_color)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        labs(title=title, subtitle=paste0("single logistic fit to 2nd half of year"), x="DoY", y=yvar_units) +
        coord_cartesian(x=range_x_actual, y=range_y_actual)


      list_plots[[current_routine]]$p2_fall <- p2_fall

      list_data[[current_routine]]$dat <- as_tibble(df_fall)
      list_data[[current_routine]]$smoothed <- as_tibble(df_smooth_fall)
      list_data[[current_routine]]$params <- mod2_fall_params




      # re-scale the fitted logistic curve from 0 to 1
      end_fitted_fall <- tail(df_smooth_fall,1)

      upr_fitted_fall <- max(df_smooth_fall$.fitted)
      lwr_fitted_fall <- min(df_smooth_fall$.fitted)


      df_fall_centered <- df_smooth_fall %>%
        left_join(dplyr::select(df_fall, c(DoY_actual, response)), by="DoY_actual") %>%
        dplyr::mutate(upr = upr_fitted_fall,
                      lwr = lwr_fitted_fall,
                      response_std = (response-lwr)/(upr-lwr),
                      .fitted_ctr_null = (.fitted-lwr)/(upr-lwr))


      EndGPP_thresholds <- data.frame(threshold = cutoff_threshold, .fitted_ctr_null = NA, DoY_actual = NA, lab = NA)

      jj <- 1
      for(jj in seq_along(cutoff_threshold)) {
        current_threshold <- cutoff_threshold[jj]
        EndGPP_thresholds[EndGPP_thresholds$threshold == current_threshold, ".fitted_ctr_null"] <- df_fall_centered %>% arrange(desc(DoY_actual)) %>% filter(.fitted_ctr_null >= current_threshold) %>% head(1) %>% pull(.fitted_ctr_null)
        EndGPP_thresholds[EndGPP_thresholds$threshold == current_threshold, "DoY_actual"] <- df_fall_centered %>% arrange(desc(DoY_actual)) %>% filter(.fitted_ctr_null >= current_threshold) %>% head(1) %>% pull(DoY_actual)
        EndGPP_thresholds[EndGPP_thresholds$threshold == current_threshold, "lab"] <- paste0("EndGPP.",round(current_threshold*100,1))
      }


      p2_threshold_fall <- df_fall_centered %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + coord_cartesian(x=range_x_actual) +
        geom_hline(yintercept=c(0,1)) +
        geom_point(aes(y=response_std),size=0.9, color="gray60") +
        geom_line(aes(y=.fitted_ctr_null),size=1,color=fitted_fall_line_color)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        geom_label(data=EndGPP_thresholds, mapping=aes(x=DoY_actual-24, y=.fitted_ctr_null, color = factor(lab),
                                                       label=paste0(round(cutoff_threshold*100,1),"%")), show.legend = F, hjust = 1, size= 2.8) +
        geom_label(data=EndGPP_thresholds, mapping=aes(x=DoY_actual+24, y=.fitted_ctr_null, color = factor(lab),
                                                       label=paste0(lab, ": ",DoY_actual)), show.legend = F, hjust = 0, fontface="bold", size= 2.8, label.size = NA, alpha=0.7) +
        geom_segment(data=EndGPP_thresholds, mapping=aes(x=DoY_actual-20, xend=DoY_actual+20, y=.fitted_ctr_null, yend=.fitted_ctr_null, color = factor(lab)), linetype="dashed", show.legend = F) +
        geom_point(data= EndGPP_thresholds, aes(x=DoY_actual,y=.fitted_ctr_null, fill=factor(lab)), shape=25, color="white", size =4, show.legend = F) +
        scale_color_manual(name = NULL,values = plotting_colors$color, breaks=plotting_colors$lab) +
        scale_fill_manual(name = NULL,values = plotting_colors$color, breaks=plotting_colors$lab) +
        labs(title=title, subtitle=paste0("EndGPP based on percentage of max ", yvar), x="DoY", y=paste0(yvar," (re-scaled)"))




      list_plots[[current_routine]]$p2_threshold_fall <- p2_threshold_fall

      EndGPP_trim <- EndGPP_thresholds %>% dplyr::select(DoY_actual, lab, threshold)

      fall_CriticalDates <- EndGPP_trim %>% arrange(DoY_actual)

      list_data[[current_routine]]$CriticalDates <- fall_CriticalDates


    } else {
      message('')
      message('  ',"Warning - model 2 fall - failed!")
      list_data[[current_routine]]$CriticalDates <- NULL
      # export_list$model_fits <- list_data
      # export_list$plots <- list_plots
      # return(export_list)
    }

    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,7) }

    CritDates <- rbind(list_data$fit2_spring$CriticalDates, list_data$fit3_fall$CriticalDates)

    if (!is.null(CritDates)) {
      CritDates <- CritDates %>% arrange(DoY_actual)
    }


    list_data$final$CritDates <- CritDates


    if (is.list(mod2_spring_summary) & is.list(mod2_fall_summary)) {
      p2  <- df %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_hline(yintercept = 0, color="gray70") +
        geom_point(aes(y=response),size=0.9, color="gray60") +
        geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color)  +
        geom_line(data = df_smooth_fall, aes(y=.fitted),size=1,color=fitted_fall_line_color)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        labs(title=title, subtitle=paste0(pad_days,"-d buffer around DoY ", peak_fitted$DoY_actual), x="DoY", y=yvar_units) +
        coord_cartesian(xlim=range_x_actual, ylim = range_y_actual)

      p2_CritDates <- df %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_hline(yintercept = 0, color="gray70") +
        coord_cartesian(xlim=range_x_actual, ylim = range_y_actual) +
        geom_point(aes(y=response),size=0.9, color="gray60") +
        geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color)  +
        geom_line(data = df_smooth_fall, aes(y=.fitted),size=1,color=fitted_fall_line_color)  +

        geom_segment(data= filter(left_join(CritDates, df_smooth_spring, by="DoY_actual"), str_detect(pattern="StartGPP", lab)), mapping=aes(x=DoY_actual-20, xend=DoY_actual+20, y=.fitted, yend=.fitted, color = factor(lab)), linetype="dashed", show.legend = F) +
        geom_segment(data= filter(left_join(CritDates, df_smooth_fall, by="DoY_actual"), str_detect(pattern="EndGPP", lab)), mapping=aes(x=DoY_actual-20, xend=DoY_actual+20, y=.fitted, yend=.fitted, color = factor(lab)), linetype="dashed", show.legend = F) +
        geom_point(data= filter(left_join(CritDates, df_smooth_spring, by="DoY_actual"), str_detect(pattern="StartGPP", lab)), aes(x=DoY_actual,y=.fitted,fill=factor(lab)), shape=24, color="white", size = 4, show.legend = F) +
        geom_point(data= filter(left_join(CritDates, df_smooth_fall, by="DoY_actual"), str_detect(pattern="EndGPP", lab)), aes(x=DoY_actual,y=.fitted,fill=factor(lab)), shape=25, color="white", size = 4, show.legend = F) +
        geom_label(data= filter(left_join(CritDates, df_smooth_spring, by="DoY_actual"), str_detect(pattern="StartGPP", lab)), mapping=aes(x=DoY_actual-24, y=.fitted, color = factor(lab), label=paste0(lab, ": ",DoY_actual)), show.legend = F, hjust = 1, fontface="bold", size= 2.8, label.size = NA, alpha=0.7) +
        geom_label(data= filter(left_join(CritDates, df_smooth_fall, by="DoY_actual"), str_detect(pattern="EndGPP", lab)), mapping=aes(x=DoY_actual+24, y=.fitted, color = factor(lab), label=paste0(lab, ": ",DoY_actual)), show.legend = F, hjust = 0, fontface="bold", size= 2.8, label.size = NA, alpha=0.7) +

        scale_color_manual(name = NULL,values = plotting_colors$color, breaks = plotting_colors$lab) +
        scale_fill_manual(name = NULL,values = plotting_colors$color, breaks = plotting_colors$lab) +

        labs(title=title, subtitle=paste0("Final transition dates"), x="DoY", y=yvar_units)+
        coord_cartesian(xlim=range_x_actual, ylim=range_y_actual)

      list_plots[["final"]]$p2 <- p2
      list_plots[["final"]]$p2_CritDates <- p2_CritDates


    }



    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,8)
      message('')
      message('  ',"Function complete!")
    }

    export_list$model_fits <- list_data
    export_list$plots <- list_plots
    return(export_list)

  } # end DblLogisticFun


  ##+ ConvertToFracyr: Convert a POSIX format date to a fractional year
  ConvertToFracyr <- function(POSIX, proc_yr) {
    POSIX <- as.Date(POSIX, "%Y-%m-%d")
    fracyr <- decimal_date(POSIX)
    fracyr_null <- fracyr - (proc_yr - 1)

    return(fracyr_null)
  } # end ConvertToFracyr

  ##+ ConvertFracyrToDoY: Convert a fractional year to DoY
  ConvertFracyrToDoY <-  function(interval = 30, xmin = 0, xmax = 3, padding = TRUE) {

    DoYBreaks <- c(1, seq(interval,366,interval))

    fracyr_seq_null <- round(lubridate::decimal_date(seq(lubridate::ymd("2000-01-01"),lubridate::ymd("2000-12-31"), by = interval))  %% 1, 3)

    DoYBreaks_df <- data.frame(cbind(fracyr_seq_null, DoYBreaks))

    if (padding) {
      # Drop any rows where the distance between the final element (DoY 360) is less than the interval size to the 1st element (DoY = 1)
      test_for_nice_scale <- (366 - tail(DoYBreaks_df$DoYBreaks,1)) < interval

      if (test_for_nice_scale) {
        DoYBreaks_df <- head(DoYBreaks_df,-1)
      }
    }


    fracyr_seq_3yrs <- c(DoYBreaks_df$fracyr_seq_null,(DoYBreaks_df$fracyr_seq_null+1),(DoYBreaks_df$fracyr_seq_null+2))

    xlim <- c(xmin, xmax)

    xrange <- xlim[2] - xlim[1]

    xmin <- xmin - 0.05*xrange
    xmax <- xmax + 0.05*xrange

    fracyrBreaks <- subset(fracyr_seq_3yrs, fracyr_seq_3yrs >= xmin & fracyr_seq_3yrs <= xmax)
    fracyrBreaks_df <- data.frame(fracyrBreaks, "fracyr_seq_null" = round(fracyrBreaks %% 1, 3))

    fracyrBreaks_final <- fracyrBreaks_df %>%
      left_join(DoYBreaks_df, "fracyr_seq_null") %>%
      mutate("lwr" = xmin, "upr" = xmax)

    return(fracyrBreaks_final)

  } # end ConvertToFracyr


  ##+ SigP: Returns a symbol based on the significance of a given p-value
  SigP <- function(pval) {
    pval <- as.numeric(pval)
    signif <- ifelse(pval<0.0001,"p < 0.0001",ifelse(pval<0.001,"p < 0.001",ifelse(pval<0.01,"p < 0.01",ifelse(pval<0.05,"p < 0.05","n.s."))))

    return(signif)
  }


  message('\nStarting GPP1800_Wrapped...\n')
  ###+ Set color scheme for transition date plots
  #+ Colors for the fitted logistic lines
  fitted_double_log_line_color <- "#E8601C"

  #+ Colors for the start of GPP, start of flux development (SFD)
  StartGPP_colors <- data.frame(season="spring",threshold = cutoff_threshold, DoY_actual = NA, lab = NA, color=NA) %>% mutate(lab = paste0("StartGPP.", round(threshold*100,1)))

  #+ Function to generate a color palette ranging from color A to color B
  colfunc.spr <- colorRampPalette(c("#332288", "#F796E4"))
  #+ Colors for the spring transition
  spring_points_palette <- colfunc.spr(length(cutoff_threshold))
  StartGPP_colors$color <- spring_points_palette
  fitted_spring_line_color <- spring_points_palette[1]

  #+ Final spring colors
  spring_colors <- StartGPP_colors %>% arrange(threshold)

  #+ Colors for the end of GPP, end of flux recession (EFR)
  EndGPP_colors <- data.frame(season="fall",threshold = cutoff_threshold, DoY_actual = NA, lab = NA, color=NA) %>% mutate(lab = paste0("EndGPP.", round(threshold*100,1)))

  colfunc.fall <- colorRampPalette(c("#009988", "#CCB719"))
  #+ Colors for the fall transition
  fall_points_palette <- colfunc.fall(length(cutoff_threshold))
  EndGPP_colors$color <- fall_points_palette
  fitted_fall_line_color <- fall_points_palette[1]


  #+ Final fall colors
  fall_colors <- EndGPP_colors %>% arrange(threshold)


  #+ Join all plotting colors
  plotting_colors <- rbind(spring_colors, fall_colors) %>% arrange(season, threshold)

  #+ Create empty dataframe with factor levels for each transition date
  StartGPP_tmp <- data.frame(order = NA, threshold = cutoff_threshold, lab = paste0("StartGPP.",round(cutoff_threshold*100,1))) %>%
    arrange(threshold) %>% mutate(order = 1:nrow(.),ypos=1:nrow(.))
  EndGPP_tmp <- data.frame(order = NA, threshold = cutoff_threshold, lab = paste0("EndGPP.",round(cutoff_threshold*100,1))) %>%
    arrange(desc(threshold)) %>% mutate(order = nrow(StartGPP_tmp)+1:nrow(.),ypos=rev(1:nrow(.)))

  #+ Join your different transition date levels into a single dataframe (for lookup later)
  CritDate_levels <- rbind(StartGPP_tmp, EndGPP_tmp) %>% as_tibble() %>% left_join(dplyr::select(plotting_colors, c("lab","color")) %>% mutate(lab = factor(lab, levels = lab)), by="lab")


  ### Part 2. Use moving window to generate light response curves and extract fit statistics ---------------
  # Determine the total number of days in dataset
  message('  \nGenerating light response curves and extracting fit statistics...\n')

  # Calculate cumulative number of days in dataset (cumu.DoY)
  # Join the timestamp dataframe to your data
  df <- dat0 %>%
    dplyr::mutate(int.date = Year*1000 + DoY, # Calculate your date as a numeric integer
                  cumu.DoY = cumsum(!duplicated(int.date))) %>% # Calculates cumulative DoY through all years
    dplyr::select(-c(int.date))

  # How many days total in your dataset?
  totdays <- floor(tail(unique(df$cumu.DoY),1))


  # Create empty dataframe to house results from looping routine
  # First, provide column names
  headers <- c(
    # date columns
    "Year", "DoY", "cumu.DoY", "date", "start_date_in_interval", "end_date_in_interval",
    # available NEE data
    "n_interval", "n_NEE_possible", "n_NEE_omitted", "n_NEE_actual", "pct_avail_NEE",
    # NEE fit parameters for nonlinear least squares (nls)
    "a_nls_NEE", "b_nls_NEE", "R2_nls_NEE", "adj.R2_nls_NEE", "RMSE_nls_NEE",
    # NEE fit parameters for nonlinear least squares (nls) with fixed b
    "a_nls_fixed_NEE", "b_nls_fixed_NEE", "R2_nls_fixed_NEE", "adj.R2_nls_fixed_NEE", "RMSE_nls_fixed_NEE",
    # Calculated GPP1800
    "GPP1800", "GPP1800_fixed")

  # Create an empty dataframe
  df.param <- tibble(as.data.frame(matrix(nrow = totdays, ncol = length(headers))))
  colnames(df.param) <- headers


  # Start progress bar
  pb <- txtProgressBar(min = 0, max = totdays, initial = 0, style = 3) # show progress bar for loop

  ###+ Start a moving window and generate NEE versus PAR curves within each window
  ###+ Curves will be used to estimate canopy GPP at light saturation (1800 PAR), or GPP1800
  report_day <- 1
  for (report_day in 1:totdays) { ## BEGIN MOVING WINDOW
    # For any window, we want to report the results of our fit on the median day
    if( (window%%2) == 0) {
      # "even" number of days
      start_day <- report_day - floor(window/2) +1
      end_day <- report_day + floor(window/2)
    } else {
      # "odd" number of days
      start_day <- report_day - floor(window/2)
      end_day <- report_day + floor(window/2)
    }

    # create a logical index for the dates in your data subset
    logical_index_for_time_interval <-  df$cumu.DoY >= start_day & df$cumu.DoY < end_day + 1
    logical_index_for_report_day <- df$cumu.DoY == report_day

    # Extract datetime info for window of interest
    df.param[report_day,"Year"] = floor(mean(df$Year[logical_index_for_report_day]))
    df.param[report_day,"DoY"] = head(df$DoY[logical_index_for_report_day],1)
    df.param[report_day,"cumu.DoY"] = head(df$cumu.DoY[logical_index_for_report_day],1)
    df.param[report_day,"date"] = head(as.character(df$date[logical_index_for_report_day]),1)
    df.param[report_day,"start_date_in_interval"] = head(as.character(df$date[logical_index_for_time_interval]),1)
    df.param[report_day,"end_date_in_interval"] = tail(as.character(df$date[logical_index_for_time_interval]),1)

    # subset data for this time interval
    dat.interval <- subset(df, logical_index_for_time_interval)

    ###+ Runs the light response function that extracts goodness of fit statistics
    #+ Note: tryCatch will continue the routine even if errors are encountered
    #+ Here you provide a dataset (the window subset), specify which columns are PAR and NEE,
    #+ and it will return a single named vector with fit statistics for this interval.
    mod <- tryCatch(LightResponseFun(dat.interval, PAR_col='PAR', flux_col='NEE'), error=function(err) NA)

    # calculate number of rows in dat.interval (include NAs)
    points_possible <- nrow(dat.interval)

    # Calculate the number of possible NEE datapoints, the number of actual NEE datapoints included in the fit model, and the percent of available data (accounting for removal of flux values at night)
    n_NEE_possible <-  as.numeric(mod["n_NEE_tot"])
    n_NEE_actual <-  as.numeric(mod["n_NEE_included"])
    n_NEE_omitted <- n_NEE_possible - n_NEE_actual

    pct_avail_NEE <- n_NEE_actual/(points_possible - n_NEE_omitted)

    # Append fit statistics to empty dataframe
    df.param[report_day,"n_interval"] = points_possible
    df.param[report_day,"n_NEE_possible"] = n_NEE_possible
    df.param[report_day,"n_NEE_omitted"] = n_NEE_omitted
    df.param[report_day,"n_NEE_actual"] = n_NEE_actual
    df.param[report_day,"pct_avail_NEE"] = pct_avail_NEE

    # nonlinear NEE with both a and b allowed to vary
    df.param[report_day,"a_nls_NEE"] = mod["a_nls_NEE"]
    df.param[report_day,"b_nls_NEE"] = mod["b_nls_NEE"]
    df.param[report_day,"R2_nls_NEE"] = mod["R2_nls_NEE"]
    df.param[report_day,"adj.R2_nls_NEE"] = mod["adj.R2_nls_NEE"]
    df.param[report_day,"RMSE_nls_NEE"] = mod["RMSE_nls_NEE"]

    # nonlinear NEE with fixed b
    df.param[report_day,"a_nls_fixed_NEE"] = mod["a_nls_fixed_NEE"]
    df.param[report_day,"b_nls_fixed_NEE"] = mod["b_nls_fixed_NEE"]
    df.param[report_day,"R2_nls_fixed_NEE"] = mod["R2_nls_fixed_NEE"]
    df.param[report_day,"adj.R2_nls_fixed_NEE"] = mod["adj.R2_nls_fixed_NEE"]
    df.param[report_day,"RMSE_nls_fixed_NEE"] = mod["RMSE_nls_fixed_NEE"]


    # Step up progress bar and start day
    setTxtProgressBar(pb,report_day)

  } ## END MOVING WINDOW

  message('  \n', 'Calculating GPP1800')
  # Calculate GPP1800 using the derived 'a' and 'b' parameters
  # option 1: nonlinear fit of NEE where both `a` and `b` are allowed to vary
  df.param$GPP1800 <- (df.param$a_nls_NEE*1800)/(1 + df.param$b_nls_NEE*1800)
  # option 2: nonlinear fit of NEE where `b` is fixed [THIS IS THE OPTION WE WILL PROCEED WITH]
  df.param$GPP1800_fixed <- (df.param$a_nls_fixed_NEE*1800)/(1 + df.param$b_nls_fixed_NEE*1800)



  ### Part 3. Analyze GPP1800 time series -----------------------
  # Make sure k_POSIXdate_plotting, start_date_in_interval, end_date_in_interval are formatted as a date
  df.param$date <- as.Date(df.param$date)
  df.param$start_date_in_interval <- as.Date(df.param$start_date_in_interval)
  df.param$end_date_in_interval <- as.Date(df.param$end_date_in_interval)

  # Select columns of interest
  df.param <- df.param %>% dplyr::select(cumu.DoY, Year, DoY, date, GPP1800_fixed)


  # Part 4. Subset data into individual process years and store in list -------------
  # Pull out unique years for this site
  years_of_record <- unique(df.param$Year)

  # For each year, we're going to subset GPP1800 data with buffer dates included
  # This means that a dataframe could have more or less than 365 days included
  message(''); message('Trimming dataset by individual process_years...')

  # Create empty list for this loop
  data_list_byYear <- list()

  # Initialize a progress bar
  pb <- txtProgressBar(min = 0, max = length(years_of_record), initial = 0, style = 3)
  j <- 1
  for (j in seq_along(years_of_record)) { # begin year loop 1 (storing fluxes)
    process_year <- years_of_record[j]

    tryCatch(
      expr = {
        Sys.sleep(0.1)

        # Determine the dates to trim your dataset by
        # Remember, we start with a center_DoY somewhere in the summer (e.g. DoY = 210), then add an equal number of days to either end of it.
        # This way we "center" our double logistic curves around the approximate peak of activity.
        # DoY 210 was determined by analyzing all site-years together from multiple sites (not shown here)
        trim_dates <- df.param %>%
          dplyr::filter(., Year == process_year) %>% # filter for the current year
          dplyr::filter(., DoY == center_DoY) %>% # filter for the center_DoY
          dplyr::summarize(start = as.Date(date) - ((366/2) + buffer_days), # if buffer_days = 45 & center_DoY = 190, the start date will be -38 days into the previous year
                           end = as.Date(date) + ((366/2) + buffer_days)) # if buffer_days = 45 & center_DoY = 190, the end date will be +52 days into the following year


        # Subset dat by trim dates and calculate a revised column for cumu.DoY (after dropping the old one)
        # Here we're creating a new annual dataset that includes days from adjacent years
        dat_byYear <- df.param %>%
          mutate(date = as.Date(date)) %>%
          dplyr::select(!cumu.DoY) %>%
          dplyr::filter(., date >= trim_dates$start & date < trim_dates$end) %>%
          dplyr::mutate(cumu.DoY = seq_len(nrow(.)),
                        fracyr = Year + ifelse(leap_year(Year), DoY/366, DoY/365),
                        fracyr_null = ConvertToFracyr(date, process_year), .after=date)

        # Convert NaNs to NA
        dat_byYear[sapply(dat_byYear, is.nan)] <- NA

        # Make sure POSIX columns are formatted to Dates
        dat_byYear$date <- as.Date(dat_byYear$date)

        # Clean up your dataframe
        dat_byYear <- dat_byYear %>%
          rename(GPP1800 = GPP1800_fixed) %>%
          dplyr::relocate(c(GPP1800), .after = everything())  %>%
          dplyr::tibble()

        # Store your dataframe in a list
        data_list_byYear[[as.character(process_year)]] <- dat_byYear

        # Remove old vars
        rm(dat_byYear, trim_dates)
      },
      # If loop fails for a particular year,
      error = function(e){
        message("")
        message("    * ERROR on process year: ", process_year)
        message("      (NAs will be assigned to data during missing years)")
        message("")
        print(e)
      }
    )


    # Step up progress bar
    setTxtProgressBar(pb,j)

  } # END YEAR LOOP 1 (STORING ANNUAL FLUXES)

  rm(j,pb, years_of_record)

  message(''); message('Binding list data by site')
  # Append the individual process years into a single dataframe
  # IMPORTANT NOTE: This is not a true time-series dataframe since it contains repeat values (i.e. each process year contains data from the year before and after)
  df_all <- dplyr::bind_rows(data_list_byYear, .id = "process_year") %>% dplyr::mutate(process_year = as.numeric(process_year)) %>%
    # Add a new column that represents Day of Year for a given process_year, but treats previous year's data as negative dates, and subsequent year's data as DoY + 365/366
    dplyr::mutate(DoY_actual = ifelse(process_year == Year, DoY, ifelse(process_year<Year & leap_year(process_year), 366+DoY,
                                                                        ifelse(process_year<Year & !leap_year(process_year), 365+DoY,
                                                                               ifelse(process_year>Year & leap_year(Year), DoY-366, DoY-365)))), .after=DoY )
  rm(data_list_byYear)


  # Create empty lists to store your data
  lst_bySiteYear_CritDates_All <- list()
  lst_bySiteYear_fitted_All <- list()
  lst_bySiteYear_smoothed_All <- list()
  lst_bySiteYear_params_All <- list()

  lst_bySiteYear_fitted_spring <- list()
  lst_bySiteYear_smoothed_spring <- list()
  lst_bySiteYear_params_spring <- list()

  lst_bySiteYear_fitted_fall <- list()
  lst_bySiteYear_smoothed_fall <- list()
  lst_bySiteYear_params_fall <- list()

  lst_bySiteYear_CritDates_forExport <- list()
  lst_bySiteYear_params_forExport <- list()
  lst_bySiteYear_predicted_forExport <- list()



  # Part 5. Fit double logistic model over individual years -------------------------------------
  message(''); message('Running double logistic models on fluxes over individual years')

  # Create empty lists to store data for each year
  lst_byYear_params <- list()
  lst_byYear_predicted <- list()
  lst_byYear_smoothed <- list()
  lst_byYear_CritDates_DerivOnly <- list()
  lst_byYear_CritDates_ThreshOnly <- list()
  lst_byYear_CritDates_All <- list()
  lst_byYear_Plots <- list()


  years_of_record <- unique(df_all$process_year)





  # Store your plots in an empty list here
  model_plots_AllYears <- list()

  # Store your model results in an empty list here
  model_results_AllYears <- list()


  # Specify the name of your y variable here
  current_var <- "GPP1800"


  # Loop through multiple years and fit a double logistic model to the GPP1800
  j <- 1
  for (j in 1:length(years_of_record)) { # BEGIN YEAR LOOP 2 (MODEL FITS)
    # Set j to the current process year (given as position within the years_of_record vector, not the actual year)
    process_year <- years_of_record[j]

    # subset df_all for the current year
    # df_byYear <- df_all[df_all$process_year %in% process_year,] %>% filter(!is.na(GPP1800)) %>% dplyr::select(process_year:fracyr_null, GPP1800)
    df_byYear <- df_all[df_all$process_year %in% process_year,] %>% filter(!is.na(.env$current_var)) %>% dplyr::select(process_year:fracyr_null, .env$current_var)

    if (nrow(df_byYear)<20) {
      message('     ','Insufficient ',current_var,' data for year (', process_year, "); Moving to next year..."); next
    }

    # Run the double logistic model (DblLogisticFun_GPP1800)
    model_results_byYear <- NA
    model_results_byYear <- suppressMessages(try(
      DblLogisticFun_GPP1800(dat = df_byYear, yvar = current_var, yvar_units = expression(GPP[1800]~"(µmol"~m^-2~s^-1*")"),
                             DoY_col = "DoY_actual", title = paste0(process_year),
                             cutoff_threshold = cutoff_threshold,
                             silence=T,  pad_days = pad_days, center_DoY = center_DoY), silent = F))


    # Store plots in lists
    model_plots_AllYears[[current_var]][[db_site]]$`initial fit results by site year`[[as.character(process_year)]] <- model_results_byYear$plots


    # Store model results in lists
    model_results_AllYears[[current_var]]$CritDates[[as.character(process_year)]] <- model_results_byYear$model_fits$final$CritDates

    model_results_AllYears[[current_var]]$fit1_firstpass$dat[[as.character(process_year)]] <- model_results_byYear$model_fits$fit1_firstpass$dat
    model_results_AllYears[[current_var]]$fit1_firstpass$params[[as.character(process_year)]] <- model_results_byYear$model_fits$fit1_firstpass$params
    model_results_AllYears[[current_var]]$fit1_firstpass$smoothed[[as.character(process_year)]] <- model_results_byYear$model_fits$fit1_firstpass$smoothed

    model_results_AllYears[[current_var]]$fit2_spring$dat[[as.character(process_year)]] <- model_results_byYear$model_fits$fit2_spring$dat
    model_results_AllYears[[current_var]]$fit2_spring$params[[as.character(process_year)]] <- model_results_byYear$model_fits$fit2_spring$params
    model_results_AllYears[[current_var]]$fit2_spring$smoothed[[as.character(process_year)]] <- model_results_byYear$model_fits$fit2_spring$smoothed

    model_results_AllYears[[current_var]]$fit3_fall$dat[[as.character(process_year)]] <- model_results_byYear$model_fits$fit3_fall$dat
    model_results_AllYears[[current_var]]$fit3_fall$params[[as.character(process_year)]] <- model_results_byYear$model_fits$fit3_fall$params
    model_results_AllYears[[current_var]]$fit3_fall$smoothed[[as.character(process_year)]] <- model_results_byYear$model_fits$fit3_fall$smoothed

    rm(model_results_byYear)


  } # END YEAR LOOP 2 (MODEL FITS)

  rm(j)

  # Part 6. Diagnostic plots of double logistic fits ------------------------
  message('')
  message('Retrieving diagnostic plots...')



  if (is.null(model_plots_AllYears[[current_var]][[db_site]]$`initial fit results by site year`)) {
    message('     ','No ', current_var, ' plots for site: ', site, " (", db,"); Moving to next site..."); next
  }



  diag_plots_final <- tibble(lists = model_plots_AllYears[[current_var]][[db_site]]$`initial fit results by site year`) %>%
    mutate(yr = row_number()) %>%
    unnest_longer(lists, indices_to = "fits") %>%
    unnest_longer(lists, indices_to = "plots")


  plot_years <- as.numeric(names(model_plots_AllYears[[current_var]][[db_site]]$`initial fit results by site year`))

  no_facet_years <- length(plot_years)

  diag_plots_by_year <- list()
  diag_plots_by_year_multipanel <- list()

  ii <- 1
  for (ii in 1:no_facet_years) {

    current_plot_year <- plot_years[[ii]]
    # diag_plots_by_year[[ii]]

    diag_plots_1 <- diag_plots_final %>% filter(yr == ii)

    total_plots <- nrow(diag_plots_1)

    # Set number of columns and rows for your facetted plot
    nrow <- 3
    ncol <- 3

    no_diag_plots <- total_plots
    no_diag_facets <- nrow * ncol
    no_diag_pages <- ceiling(no_diag_plots/no_diag_facets)

    jj <- 1
    for (jj in 1:total_plots) {

      diag_plots_by_year[[as.character(current_plot_year)]][[as.character(jj)]] <- diag_plots_1[[jj,1]][[1]]

    }

    # Set number of columns and rows for your facetted plot
    nrow <- 3
    ncol <- 3

    no_plots <- total_plots
    no_facets <- nrow * ncol
    no_pages <- ceiling(no_plots/no_facets)

    diag_plots_by_year_facets <- list()


    kk <- 1
    if (no_plots < no_facets) {
      diag_plots_by_year_facets[[as.character(kk)]] <- wrap_elements(wrap_plots(diag_plots_by_year[[as.character(current_plot_year)]], nrow = nrow, ncol = ncol)) #+ ggSiteTitle2(site.info) + theme_pheno()
    } else {
      if (no_pages == 2) {
        for (kk in 1:no_pages) {

          if (kk == 1) {
            diag_plots_by_year_facets[[as.character(kk)]] <- wrap_elements(wrap_plots(diag_plots_by_year[[as.character(current_plot_year)]][1:no_facets], nrow = nrow, ncol = ncol)) #+ ggSiteTitle2(site.info) + theme_pheno()
          }

          if (kk == 2) {
            diag_plots_by_year_facets[[as.character(kk)]] <- wrap_elements(wrap_plots(diag_plots_by_year[[as.character(current_plot_year)]][seq(no_facets+1,no_plots)], nrow = nrow, ncol = ncol)) #+ ggSiteTitle2(site.info) + theme_pheno()
          }

        }
      }
    }



    MAIN_LIST$plots$diagnostics[[as.character(current_plot_year)]] <- diag_plots_by_year_facets

    class(diag_plots_by_year_facets) <- c("arrangelist", class(diag_plots_by_year_facets))
    rm(kk)

    diag_plots_by_year_multipanel[[as.character(current_plot_year)]] <- diag_plots_by_year_facets

  } # END LOOP THRU FACET YEARS

  if (!is.null(plot_export_path)) {
    message('')
    message('    ', 'Exporting ', current_var, ' plot (1/2): ')

    pdf(paste0(plot_export_path, "GPP1800_method/1_diagnostic plots by site", "/", sprintf("%s_%s", db_site, paste0(current_var," fit diagnostics.pdf") )),
        width = 12, height = 9)
    invisible(lapply(unlist(diag_plots_by_year_multipanel, recursive=FALSE), print))
    dev.off()
  }



  # Part 7. Summarize your transition date results -----------------------------
  if (nrow(bind_rows(model_results_AllYears[[current_var]]$CritDates, .id = "process_year")) > 0) {
    CritDates_AllYears <- bind_rows(model_results_AllYears[[current_var]]$CritDates, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(df_all, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>% mutate(yvar = current_var)
  } else {
    CritDates_AllYears <- NULL
  }

  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit1_firstpass$dat, .id = "process_year")) > 0) {
    DblLog_fitted_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit1_firstpass$dat, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(df_all, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>% mutate(yvar = current_var)
  } else {
    DblLog_fitted_AllYears <- NULL
  }

  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit1_firstpass$smoothed, .id = "process_year")) > 0) {
    DblLog_smoothed_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit1_firstpass$smoothed, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(df_all, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>%
      left_join(dplyr::select(DblLog_fitted_AllYears, c(process_year, DoY_actual, response)), by = c("process_year", "DoY_actual")) %>%
      relocate(response, .after = "date")  %>% mutate(yvar = current_var)
  } else {
    DblLog_smoothed_AllYears <- NULL
  }

  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit1_firstpass$params, .id = "process_year")) > 0) {
    DblLog_params_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit1_firstpass$params, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year))  %>% mutate(yvar = current_var)
  } else {
    DblLog_params_AllYears <- NULL
  }


  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit2_spring$dat, .id = "process_year")) > 0) {
    spring_fitted_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit2_spring$dat, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(df_all, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>% mutate(yvar = current_var)
  } else {
    spring_fitted_AllYears <- NULL
  }

  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit2_spring$smoothed, .id = "process_year")) > 0) {
    spring_smoothed_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit2_spring$smoothed, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(df_all, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>%
      left_join(dplyr::select(spring_fitted_AllYears, c(process_year, DoY_actual, response)), by = c("process_year", "DoY_actual")) %>%
      relocate(response, .after = "date") %>% mutate(yvar = current_var)
  } else {
    spring_smoothed_AllYears <- NULL
  }

  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit2_spring$params, .id = "process_year")) > 0) {
    spring_params_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit2_spring$params, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>% mutate(yvar = current_var)
  } else {
    spring_params_AllYears <- NULL
  }




  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit3_fall$dat, .id = "process_year")) > 0) {
    fall_fitted_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit3_fall$dat, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(df_all, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>% mutate(yvar = current_var)
  } else {
    fall_fitted_AllYears <- NULL
  }

  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit3_fall$smoothed, .id = "process_year")) > 0) {
    fall_smoothed_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit3_fall$smoothed, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(df_all, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>%
      left_join(dplyr::select(fall_fitted_AllYears, c(process_year, DoY_actual, response)), by = c("process_year", "DoY_actual")) %>%
      relocate(response, .after = "date") %>% mutate(yvar = current_var)
  } else {
    fall_smoothed_AllYears <- NULL
  }

  if (nrow(bind_rows(model_results_AllYears[[current_var]]$fit3_fall$params, .id = "process_year")) > 0) {
    fall_params_AllYears <- bind_rows(model_results_AllYears[[current_var]]$fit3_fall$params, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>% mutate(yvar = current_var)
  } else {
    fall_params_AllYears <- NULL
  }



  if (!is.null(spring_smoothed_AllYears) & !is.null(fall_smoothed_AllYears)) {
    spring_CritDates_AllYears <- filter(CritDates_AllYears, str_detect(pattern = "StartGPP", string=lab)) %>%
      left_join(dplyr::select(spring_smoothed_AllYears, c(process_year, DoY_actual, .fitted)), by = c("process_year", "DoY_actual"))
    fall_CritDates_AllYears <- filter(CritDates_AllYears, str_detect(pattern = "EndGPP", string=lab)) %>%
      left_join(dplyr::select(fall_smoothed_AllYears, c(process_year, DoY_actual, .fitted)), by = c("process_year", "DoY_actual"))
  } else if (is.null(spring_smoothed_AllYears) & !is.null(fall_smoothed_AllYears)) {
    spring_CritDates_AllYears <- NULL
    fall_CritDates_AllYears <- filter(CritDates_AllYears, str_detect(pattern = "EndGPP", string=lab)) %>%
      left_join(dplyr::select(fall_smoothed_AllYears, c(process_year, DoY_actual, .fitted)), by = c("process_year", "DoY_actual"))
  } else if (!is.null(spring_smoothed_AllYears) & is.null(fall_smoothed_AllYears)) {
    spring_CritDates_AllYears <- filter(CritDates_AllYears, str_detect(pattern = "StartGPP", string=lab)) %>%
      left_join(dplyr::select(spring_smoothed_AllYears, c(process_year, DoY_actual, .fitted)), by = c("process_year", "DoY_actual"))
    fall_CritDates_AllYears <- NULL
  } else {
    spring_CritDates_AllYears <- NULL
    fall_CritDates_AllYears <- NULL
  }



  lst_bySiteYear_CritDates_All[[current_var]][[db_site]] <- CritDates_AllYears

  lst_bySiteYear_fitted_All[[current_var]][[db_site]] <- DblLog_fitted_AllYears
  lst_bySiteYear_smoothed_All[[current_var]][[db_site]] <- DblLog_smoothed_AllYears
  lst_bySiteYear_params_All[[current_var]][[db_site]] <- DblLog_params_AllYears

  lst_bySiteYear_fitted_spring[[current_var]][[db_site]] <- spring_fitted_AllYears
  lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] <- spring_smoothed_AllYears
  lst_bySiteYear_params_spring[[current_var]][[db_site]] <- spring_params_AllYears

  lst_bySiteYear_fitted_fall[[current_var]][[db_site]] <- fall_fitted_AllYears
  lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] <- fall_smoothed_AllYears
  lst_bySiteYear_params_fall[[current_var]][[db_site]] <- fall_params_AllYears



  if (!is.null(lst_bySiteYear_params_spring[[current_var]][[db_site]]) & !is.null(lst_bySiteYear_params_fall[[current_var]][[db_site]])) {
    bySiteYear_params_forExport <- rbind(lst_bySiteYear_params_spring[[current_var]][[db_site]], lst_bySiteYear_params_fall[[current_var]][[db_site]]) %>% arrange(process_year, model)
  } else if (!is.null(lst_bySiteYear_params_spring[[current_var]][[db_site]]) & is.null(lst_bySiteYear_params_fall[[current_var]][[db_site]])) {
    bySiteYear_params_forExport <- lst_bySiteYear_params_spring[[current_var]][[db_site]] %>% arrange(process_year, model)
  } else if (is.null(lst_bySiteYear_params_spring[[current_var]][[db_site]]) & !is.null(lst_bySiteYear_params_fall[[current_var]][[db_site]])) {
    bySiteYear_params_forExport <- lst_bySiteYear_params_fall[[current_var]][[db_site]] %>% arrange(process_year, model)
  } else {
    bySiteYear_params_forExport <- NULL
  }


  if (!is.null(spring_smoothed_AllYears) & !is.null(fall_smoothed_AllYears)) {
    spr_tmp <- spring_smoothed_AllYears %>%
      rename(.fitted_spr = .fitted) %>%
      dplyr::select(!c(response))

    fall_tmp <- fall_smoothed_AllYears %>%
      rename(.fitted_fall = .fitted) %>%
      dplyr::select(!c(response))

    bySiteYear_predicted_forExport <- DblLog_smoothed_AllYears %>%
      dplyr::select(!c(.fitted)) %>%
      left_join(spr_tmp, by = c("db_site", "process_year", "DoY_actual", "date", "yvar")) %>%
      left_join(fall_tmp, by = c("db_site", "process_year", "DoY_actual", "date", "yvar"))

  } else if (is.null(spring_smoothed_AllYears) & !is.null(fall_smoothed_AllYears)) {
    fall_tmp <- fall_smoothed_AllYears %>%
      rename(.fitted_fall = .fitted) %>%
      dplyr::select(!c(response))

    bySiteYear_predicted_forExport <- DblLog_smoothed_AllYears %>%
      dplyr::select(!c(.fitted)) %>%
      left_join(fall_tmp, by = c("db_site", "process_year", "DoY_actual", "date", "yvar"))

  } else if (!is.null(spring_smoothed_AllYears) & is.null(fall_smoothed_AllYears)) {
    spr_tmp <- spring_smoothed_AllYears %>%
      rename(.fitted_spr = .fitted) %>%
      dplyr::select(!c(response))

    bySiteYear_predicted_forExport <- DblLog_smoothed_AllYears %>%
      dplyr::select(!c(.fitted)) %>%
      left_join(spr_tmp, by = c("db_site", "process_year", "DoY_actual", "date", "yvar"))
  } else {
    bySiteYear_predicted_forExport <- DblLog_smoothed_AllYears
  }



  lst_bySiteYear_CritDates_forExport[[current_var]][[db_site]] <- lst_bySiteYear_CritDates_All[[current_var]][[db_site]]
  lst_bySiteYear_params_forExport[[current_var]][[db_site]] <- bySiteYear_params_forExport
  lst_bySiteYear_predicted_forExport[[current_var]][[db_site]] <- bySiteYear_predicted_forExport



  # Part 8. Export files for individual sites---------------------------------------------
  if (!is.null(df_export_path)) {
    outfile_i <- sprintf('%s_%s_%s', db_site, current_var, "DoubleLog_CritDates.txt")
    outfile_j <- sprintf('%s_%s_%s', db_site, current_var, "DoubleLog_Params.txt")
    outfile_k <- sprintf('%s_%s_%s', db_site, current_var, "DoubleLog_Predicted.txt")


    tryCatch(expr = {
      write.table(lst_bySiteYear_CritDates_forExport[[current_var]][[db_site]], file = paste0(df_export_path, "GPP1800_method/1_Site-specific flux CritDates/", outfile_i),
                  sep = "\t", row.names = FALSE,
                  col.names = TRUE,
                  append = FALSE)
    },error=function(err) NA)


    tryCatch(expr = {
      write.table(lst_bySiteYear_params_forExport[[current_var]][[db_site]], file = paste0(df_export_path, "GPP1800_method/2_Site-specific model parameters/", outfile_j),
                  sep = "\t", row.names = FALSE,
                  col.names = TRUE,
                  append = FALSE)
    },error=function(err) NA)


    tryCatch(expr = {
      write.table(lst_bySiteYear_predicted_forExport[[current_var]][[db_site]], file = paste0(df_export_path, "GPP1800_method/3_Site-specific double logistic fit data/", outfile_k),
                  sep = "\t", row.names = FALSE,
                  col.names = TRUE,
                  append = FALSE)
    },error=function(err) NA)


    rm(outfile_i, outfile_j, outfile_k)

  }  # END IF EXPORT FILES

  ###+ Store data to a list
  MAIN_LIST$data$CritDates <- lst_bySiteYear_CritDates_forExport[[current_var]][[db_site]]
  MAIN_LIST$data$parameters <- lst_bySiteYear_params_forExport[[current_var]][[db_site]]
  MAIN_LIST$data$predicted <- lst_bySiteYear_predicted_forExport[[current_var]][[db_site]]



  # Part 9. Export plots for individual site-years---------------------------------------------
  if (is.null(lst_bySiteYear_fitted_All[[current_var]][[db_site]])) {
    message('     ','No model fits (', current_var, ') for site: ', db_site, "; Moving to next site..."); next
  }


  yrange <- range(lst_bySiteYear_smoothed_All[[current_var]][[db_site]]$.fitted)
  ypad <- 0.1*diff(yrange)

  ylims <- c(yrange[1]-ypad, yrange[2]+ypad)
  xlims <- c(center_DoY - (366/2) - buffer_days-20, center_DoY + (366/2) + buffer_days+20)

  if (diff(range(ylims)) > 30) {
    if (ylims[1] < -5) ylims[1] <- -2
    if (ylims[2] > 50) ylims[2] <- 40
  }


  plot_IndivYears_base <- lst_bySiteYear_fitted_All[[current_var]][[db_site]] %>%
    ggplot() +
    labs(x="DoY",
         y = expression(atop(paste("GPP"[1800]," (fixed 'b' coeff.)"), paste("(µmol ",CO[2]," ",m^-2," ",s^-1,")")))) +
    theme_pheno()



  plot_IndivYears_base_wCritDates <- plot_IndivYears_base +
    geom_point(aes(x=DoY_actual, y=response, group=factor(process_year)), size =1, alpha = 0.2) +
    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_point(data= lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual", "date")),
                 mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = CritDate_levels$lab), group=factor(process_year)), shape=24, color="white", size=3) } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_point(data= lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual", "date")),
                 mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = CritDate_levels$lab), group=factor(process_year)), shape=25, color="white", size=3) } +
    scale_color_manual(name = NULL,values = CritDate_levels$color, breaks= CritDate_levels$lab) +
    scale_fill_manual(name = NULL,values = CritDate_levels$color, breaks= CritDate_levels$lab) +
    theme(legend.position=c(.15,0.6)) +
    coord_cartesian(y=ylims, x=xlims)


  plot_IndivYears_base_wFitLines <- plot_IndivYears_base +

    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_line(data= lst_bySiteYear_smoothed_spring[[current_var]][[db_site]],
                mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, color=fitted_spring_line_color) } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_line(data= lst_bySiteYear_smoothed_fall[[current_var]][[db_site]],
                mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, color=fitted_fall_line_color)} +
    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_point(data= lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual", "date")),
                 mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = CritDate_levels$lab), group=factor(process_year)), shape=24, color="white", size=3) } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_point(data= lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual", "date")),
                 mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = CritDate_levels$lab), group=factor(process_year)), shape=25, color="white", size=3) } +

    scale_color_manual(name = NULL,values = CritDate_levels$color, breaks= CritDate_levels$lab) +
    scale_fill_manual(name = NULL,values = CritDate_levels$color, breaks= CritDate_levels$lab) +
    coord_cartesian(y=ylims, x=xlims)



  spring_fit_bySite <- NULL
  suppressWarnings(try(spring_fit_bySite <- lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] %>%
                         left_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual", "date", "yvar")), silent = TRUE))

  fall_fit_bySite <- NULL
  suppressWarnings(try(fall_fit_bySite <- lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] %>%
                         left_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual", "date", "yvar")), silent = TRUE))




  plot_IndivYears_base_forFacets <- plot_IndivYears_base +
    geom_point(aes(x=DoY_actual, y=response, group=factor(process_year)), size =1, alpha = 0.2) +

    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_line(data= lst_bySiteYear_smoothed_spring[[current_var]][[db_site]],
                mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, color=fitted_spring_line_color) } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_line(data= lst_bySiteYear_smoothed_fall[[current_var]][[db_site]],
                mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, color=fitted_fall_line_color) } +

    # segments pointing down from transition date
    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_segment(data=lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] %>% dplyr::select(db_site, process_year, DoY_actual, response, .fitted) %>%
                     right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual")) %>%
                     filter(str_detect(string=lab, pattern="StartGPP")), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-10, yend=.fitted, color=factor(lab)), show.legend = F) } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_segment(data=lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] %>% dplyr::select(db_site, process_year, DoY_actual, response, .fitted) %>%
                     right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual")) %>%
                     filter(str_detect(string=lab, pattern="EndGPP")), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-10, yend=.fitted, color=factor(lab)), show.legend = F) } +

    # segments pointing horizontally from transition date
    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_segment(data=lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] %>% dplyr::select(db_site, process_year, DoY_actual, response, .fitted) %>%
                     right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual")) %>% filter(str_detect(string=lab, pattern="StartGPP")),
                   mapping=aes(x=DoY_actual-20, xend= DoY_actual+20,y=.fitted, yend=.fitted, color=factor(lab)), show.legend = F, linetype="dashed")  } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_segment(data=lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] %>% dplyr::select(db_site, process_year, DoY_actual, response, .fitted) %>%
                     right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]], by = c("db_site", "process_year", "DoY_actual")) %>% filter(str_detect(string=lab, pattern="EndGPP")),
                   mapping=aes(x=DoY_actual-20, xend= DoY_actual+20,y=.fitted, yend=.fitted, color=factor(lab)), show.legend = F, linetype="dashed") } +


    # points denoting transition dates
    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_point(data= lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]] %>% filter(str_detect(string=lab, pattern="StartGPP")), by = c("db_site", "process_year", "DoY_actual", "date", "yvar")),
                 mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = CritDate_levels$lab), group=factor(process_year)), shape=24, color="white", size=3) } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_point(data= lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]] %>% filter(str_detect(string=lab, pattern="EndGPP")), by = c("db_site", "process_year", "DoY_actual", "date", "yvar")),
                 mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = CritDate_levels$lab), group=factor(process_year)), shape=25, color="white", size=3)  } +


    # labels for transition dates
    {if(!is.null(lst_bySiteYear_smoothed_spring[[current_var]][[db_site]]))
      geom_label(data=lst_bySiteYear_smoothed_spring[[current_var]][[db_site]] %>% dplyr::select(db_site, process_year, DoY_actual, response, .fitted) %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]] %>% filter(str_detect(string=lab, pattern="StartGPP")), by = c("db_site", "process_year", "DoY_actual")),
                 mapping=aes(x=DoY_actual-24, y=.fitted, color = factor(lab), label=paste0(lab, ": ",DoY_actual)), show.legend = F, hjust = 1, fontface="bold", size= 2.8, label.size = NA, alpha=0.7)  } +
    {if(!is.null(lst_bySiteYear_smoothed_fall[[current_var]][[db_site]]))
      geom_label(data=lst_bySiteYear_smoothed_fall[[current_var]][[db_site]] %>% dplyr::select(db_site, process_year, DoY_actual, response, .fitted) %>%
                   right_join(lst_bySiteYear_CritDates_All[[current_var]][[db_site]] %>% filter(str_detect(string=lab, pattern="EndGPP")), by = c("db_site", "process_year", "DoY_actual")),
                 mapping=aes(x=DoY_actual+24, y=.fitted, color = factor(lab), label=paste0(lab, ": ",DoY_actual)), show.legend = F, hjust = 0, fontface="bold", size= 2.8, label.size = NA, alpha=0.7)  } +


    scale_color_manual(name=NULL, values = CritDate_levels$color, breaks=CritDate_levels$lab) +
    scale_fill_manual(name=NULL, values = CritDate_levels$color, breaks=CritDate_levels$lab) +
    coord_cartesian(y=c(0,ylims[2]), x=xlims) +
    theme(legend.position = "bottom",
          legend.title = element_blank()) +
    guides(fill = guide_legend(nrow = 1),
           color = guide_legend(nrow = 1))


  m <- 1
  # Loop through each year
  for (m in seq_along(unique(lst_bySiteYear_fitted_All[[current_var]][[db_site]]$process_year))) {
    current_year <- unique(lst_bySiteYear_fitted_All[[current_var]][[db_site]]$process_year)[m]

    plot_facet_m <- plot_IndivYears_base_forFacets +
      ggforce::facet_wrap_paginate(. ~ process_year, ncol = 1, nrow = 1, page = m)

    plot_facet_m <- wrap_elements(plot_facet_m) #+ ggSiteTitle2(site.info) + theme_pheno()

    MAIN_LIST$plots$ALLCritDates[[as.character(current_year)]] <- plot_facet_m
  }



  # Set number of columns and rows for your facetted plot
  nrow <- 2
  ncol <- 2

  no_dat_years <- length(unique(lst_bySiteYear_fitted_All[[current_var]][[db_site]]$process_year))
  no_facets <- nrow * ncol
  no_pages <- ceiling(no_dat_years/no_facets)

  Plots_byYear_facets <- list()


  m <- 1
  for (m in 1:no_pages) {

    plot_facet_m <- plot_IndivYears_base_forFacets +
      ggforce::facet_wrap_paginate(. ~ process_year, ncol = ncol, nrow = nrow, page = m)

    plot_facet_m <- wrap_elements(plot_facet_m) #+ ggSiteTitle2(site.info) + theme_pheno()

    Plots_byYear_facets[[m]] <- plot_facet_m

  }

  # store plots in a list
  MAIN_LIST$plots$CritDates <- Plots_byYear_facets

  class(Plots_byYear_facets) <- c("arrangelist", class(Plots_byYear_facets))
  rm(m)



  if (!is.null(plot_export_path)) {
    message('')
    message('    ', 'Exporting ', current_var, ' plot (2/2): ')
    pdf(paste0(plot_export_path, "GPP1800_method/2_GPP1800 transition dates_faceted_byYear", "/", sprintf("%s_%s", db_site, paste0(current_var," transition dates_faceted_byYear.pdf"))),
        width = 12, height = 9)
    invisible(lapply(Plots_byYear_facets, print))
    dev.off()
  }




  message('\nEnding GPP1800_Wrapped...\n')

  return(MAIN_LIST)


} # end GPP1800_Wrapped



###+ TsoilCV_Wrapped
###+ Wrapper function that reads in a time series dataframe of Tsoil, and returns seasonal transition dates based on a moving window of Tsoil coefficient of variation.
TsoilCV_Wrapped <- function(dat, temp_col, POSIX_col, hr_col, window, db_site = "XXX_XX-xxx",
                            cutoff_threshold, center_DoY, buffer_days, pad_days,
                            plot_export_path=NULL, df_export_path=NULL) {

  MAIN_LIST <- list()


  # Part 1. Setup and directory handling ------------------------------------


  # Extract the database name and site name from the 'db_site' string
  db <- substr(x = db_site, start = 1, stop = 3)
  site <- str_remove(db_site, paste0(db, "_"))


  if (!is.null(df_export_path)) {
    # If outpath and main directory are supplied, the user can choose where they will be exported to
    if (!dir.exists(df_export_path)) {
      message(paste('Warning! No file export directory exists!'))
      x <- askYesNo(paste("Would you like to create a new directory in: \n",df_export_path))
      if (x) {
        dir.create(file.path(paste0(df_export_path, "TsoilCV_method/1_Site-specific Tsoil_CV CritDates/")), showWarnings = FALSE, recursive = TRUE)
        dir.create(file.path(paste0(df_export_path, "TsoilCV_method/2_Site-specific model parameters/")), showWarnings = FALSE, recursive = TRUE)
        dir.create(file.path(paste0(df_export_path, "TsoilCV_method/3_Site-specific double logistic fit data/")), showWarnings = FALSE, recursive = TRUE)
      }
    } else {
      dir.create(file.path(paste0(df_export_path, "TsoilCV_method/1_Site-specific Tsoil_CV CritDates/")), showWarnings = FALSE, recursive = TRUE)
      dir.create(file.path(paste0(df_export_path, "TsoilCV_method/2_Site-specific model parameters/")), showWarnings = FALSE, recursive = TRUE)
      dir.create(file.path(paste0(df_export_path, "TsoilCV_method/3_Site-specific double logistic fit data/")), showWarnings = FALSE, recursive = TRUE)
    }
  }




  if (!is.null(plot_export_path)) {
    # If outpath and main directory are supplied, the user can choose where they will be exported to
    if (!dir.exists(plot_export_path)) {
      message(paste('Warning! No plot export directory exists!'))
      x <- askYesNo(paste("Would you like to create a new directory in: \n",plot_export_path))
      if (x) {
        dir.create(file.path(paste0(plot_export_path, "TsoilCV_method/1_diagnostic plots by site/")), showWarnings = FALSE, recursive = TRUE)
        dir.create(file.path(paste0(plot_export_path, "TsoilCV_method/2_Tsoil CV transition dates_faceted_byYear/")), showWarnings = FALSE, recursive = TRUE)
      }
    } else {
      dir.create(file.path(paste0(plot_export_path, "TsoilCV_method/1_diagnostic plots by site/")), showWarnings = FALSE, recursive = TRUE)
      dir.create(file.path(paste0(plot_export_path, "TsoilCV_method/2_Tsoil CV transition dates_faceted_byYear/")), showWarnings = FALSE, recursive = TRUE)
    }
  }


  ###+ Reshape dataframe
  dat0 <- dat %>%
    dplyr::select(any_of(c(POSIX_col, temp_col)), everything()) %>%
    rename(Tsoil = .env$temp_col,
           date = .env$POSIX_col,
           Hour = .env$hr_col) %>%
    mutate(date = as.Date(date),
           Year = lubridate::year(date),
           DoY = lubridate::yday(date), .after="date")

  # Determine which years you have available for this data record, as well as the start and end of the record
  years_of_record <- sort(unique(dat0$Year))
  start_year <- years_of_record[1]
  end_year <- tail(years_of_record,1)


  ###+ Set up custom functions
  ##+ fit_DBL_LOGISTIC: Double logistic model from Yang and Noormets (2021), editted by John Zobitz
  fit_DBL_LOGISTIC <- function(x, f0, a1, b1, t1, c1, a2, b2, t2, c2) {
    f0 + (a1/(1+exp(-b1*(x-t1)))^c1) - (a2/(1+exp(-b2*(x-t2)))^c2)
  }

  ##+ fit_SGL_LOGISTIC: Single logistic model from Yang and Noormets (2021), editted by John Zobitz
  fit_SGL_LOGISTIC <- function(x, f0, a1, b1, t1, c1) {
    f0 + (a1/(1+exp(-b1*(x-t1)))^c1)
  }

  ##+ TsoilCVFun: Function that calculates Tsoil coefficient of variation over moving window
  TsoilCVFun <- function(x) {
    middle_cumu.DoY <- x

    if (x == tail(seq(length.out = no_days, by=1),1)) return()

    # if window size is an even number
    if (window%%2 == 0) {
      start_cumu.DoY <- middle_cumu.DoY - floor(window/2) + 1
      end_cumu.DoY <- middle_cumu.DoY + floor(window/2)
    } else {
      start_cumu.DoY <- middle_cumu.DoY - floor(window/2)
      end_cumu.DoY <- middle_cumu.DoY + floor(window/2)
    }

    middle_date <-  time_stamped_df %>%  filter(cumu.DoY == middle_cumu.DoY) %>% pull(date)
    start_date <-  time_stamped_df %>%  filter(cumu.DoY == start_cumu.DoY) %>% pull(date)
    end_date <-  time_stamped_df %>%  filter(cumu.DoY == end_cumu.DoY) %>% pull(date)

    if (length(end_date) == 0 | length(start_date) == 0 ) return()

    data_for_current_window <- time_stamped_df %>%
      filter(cumu.DoY >= start_cumu.DoY & cumu.DoY <= end_cumu.DoY) %>%
      left_join(df, by = "date") %>% filter(!is.na(Tsoil_K))

    if (nrow(data_for_current_window) < 10) return()

    no_days_actual <- unique(data_for_current_window$date)

    # Changed on 220414 discussion with DB
    final_data_for_window <- data_for_current_window %>% ungroup() %>%
      summarize(no_days_selected = .env$window,
                no_days_actual = length(unique(date)),
                no_obs_actual = nrow(.),
                Tsoil_K_mean = mean(Tsoil_K),
                Tsoil_K_sd = sd(Tsoil_K),
                Tsoil_CV = (Tsoil_K_sd/Tsoil_K_mean) ) %>%
      mutate(start_date= as.Date(start_date),
             end_date = as.Date(end_date),
             date = as.Date(middle_date),
             cumu.DoY = middle_cumu.DoY, .before= everything())

    return(final_data_for_window)
  } # end TsoilCVFun


  ##+ theme_pheno: Function to set custom plotting themes
  theme_pheno <- function() {
    theme(
      plot.title = element_text(color="black", hjust = 0.5, size=14, face="bold"),
      plot.subtitle = element_text(color="black", hjust = 0.5, size=12),
      axis.line=element_line(size=0.75),
      axis.title.x=element_text(size=14,color="black"),
      axis.text.x=element_text(size=12,color="black"),
      axis.title.y=element_text(size=14,color="black"),
      axis.text.y=element_text(size=12,color="black"),
      legend.title=element_text(size=11,color="black"),
      legend.title.align = 0.5,
      legend.text=element_text(size=10,color="black"),
      legend.background=element_blank(),
      legend.key=element_blank(),
      legend.key.size=unit(1,"lines"),
      panel.grid.major = element_line(linetype = "dotted", color = "gray"),
      panel.grid.minor=element_blank(),
      panel.background=element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = 12, face = "bold"),
      strip.placement = "outside"
    )
  } # end theme_pheno


  ##+ ConvertToFracyr: Convert a POSIX format date to a fractional year
  ConvertToFracyr <- function(POSIX, proc_yr) {
    POSIX <- as.Date(POSIX, "%Y-%m-%d")
    fracyr <- decimal_date(POSIX)
    fracyr_null <- fracyr - (proc_yr - 1)

    return(fracyr_null)
  } # end ConvertToFracyr

  ##+ ConvertFracyrToDoY: Convert a fractional year to DoY
  ConvertFracyrToDoY <-  function(interval = 30, xmin = 0, xmax = 3, padding = TRUE) {

    DoYBreaks <- c(1, seq(interval,366,interval))

    fracyr_seq_null <- round(lubridate::decimal_date(seq(lubridate::ymd("2000-01-01"),lubridate::ymd("2000-12-31"), by = interval))  %% 1, 3)

    DoYBreaks_df <- data.frame(cbind(fracyr_seq_null, DoYBreaks))

    if (padding) {
      # Drop any rows where the distance between the final element (DoY 360) is less than the interval size to the 1st element (DoY = 1)
      test_for_nice_scale <- (366 - tail(DoYBreaks_df$DoYBreaks,1)) < interval

      if (test_for_nice_scale) {
        DoYBreaks_df <- head(DoYBreaks_df,-1)
      }
    }


    fracyr_seq_3yrs <- c(DoYBreaks_df$fracyr_seq_null,(DoYBreaks_df$fracyr_seq_null+1),(DoYBreaks_df$fracyr_seq_null+2))

    xlim <- c(xmin, xmax)

    xrange <- xlim[2] - xlim[1]

    xmin <- xmin - 0.05*xrange
    xmax <- xmax + 0.05*xrange

    fracyrBreaks <- subset(fracyr_seq_3yrs, fracyr_seq_3yrs >= xmin & fracyr_seq_3yrs <= xmax)
    fracyrBreaks_df <- data.frame(fracyrBreaks, "fracyr_seq_null" = round(fracyrBreaks %% 1, 3))

    fracyrBreaks_final <- fracyrBreaks_df %>%
      left_join(DoYBreaks_df, "fracyr_seq_null") %>%
      mutate("lwr" = xmin, "upr" = xmax)

    return(fracyrBreaks_final)

  } # end ConvertToFracyr


  ##+ SigP: Returns a symbol based on the significance of a given p-value
  SigP <- function(pval) {
    pval <- as.numeric(pval)
    signif <- ifelse(pval<0.0001,"p < 0.0001",ifelse(pval<0.001,"p < 0.001",ifelse(pval<0.01,"p < 0.01",ifelse(pval<0.05,"p < 0.05","n.s."))))

    return(signif)
  }


  ##+ DblLogisticFun_TsoilCV: Function that fits a double logistic curve to annual datasets of Tsoil CV and extracts transition dates
  DblLogisticFun_TsoilCV <- function(dat, y_col, DoY_col, title, cutoff_threshold, silence=T, pad_days, center_DoY, method_colors, fitted_double_log_line_color, fitted_spring_line_color, fitted_fall_line_color) {

    # Part 1. Fitting double logistic model
    param_names <- c("f0","a1","b1","c1","t1","a2","b2","c2","t2")
    empty_param_df <- data.frame(term=param_names, estimate=as.numeric(NA), model=NA, dataset=NA)

    # Set up progress bar
    if (!silence) { pb <- txtProgressBar(min = 0, max = 8, initial = 0, style = 3) }

    df <- dat %>% dplyr::select(all_of(c(DoY_col, y_col)))

    colnames(df)[colnames(df) %in% y_col] <- "Tsoil_CV"
    colnames(df)[colnames(df) %in% DoY_col] <- "DoY_actual"


    if (nrow(df)==0) {
      message('')
      message('  ',"Warning! No ", y_col, " data to analyze!")
      return(df)
    }



    loop_routine <- c("fit1_firstpass", "fit2_spring", "fit3_fall")
    list_data <- list()
    list_plots <- list()
    export_list <- list()

    export_list$dat <- as_tibble(df)


    # fit1_firstpass
    # message('  ',"Running model 1...")
    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,1) }
    current_routine <- loop_routine[1]

    # plot 1
    p1a <- df %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_point(aes(y = Tsoil_CV), size= 0.9, color="gray60") + labs(title=title, subtitle=paste0(y_col, " data"))
    list_plots[[current_routine]]$p1a <- p1a

    # Compute the range of your y variable
    # Here we're going to set our f0 and a parameters as the range of your measured y var
    range_y <- quantile(df$Tsoil_CV, probs= c(0.05,0.95), na.rm = T)
    f0_0 <- range_y[["5%"]]
    a1_0 <-  range_y[["95%"]] -  range_y[["5%"]]
    a2_0 <- a1_0


    # Fit a double logistic model to your Tsoil_CV, using some basic starting values
    # Set f0 to the lower 5% quantile of Tsoil_CV (this should be the value of Tsoil_CV during the dormant season, ie our baseline)
    # Set a1 and a2 to the distance between the upper 95% quantile and the lower 5% quantile (rannge in data that dictates how high the peak should go)

    # First set your model results to NA (helps to catch errors)
    mod1_summary <- NA
    suppressWarnings(try(mod1_summary<-minpack.lm::nlsLM(Tsoil_CV ~ fit_DBL_LOGISTIC(x=DoY_actual, f0, a1, b1, t1=110, c1, a2, b2, t2=220, c2),
                                                         start=list( f0=f0_0, a1=a1_0, b1=0.1, c1=5, a2=a2_0, b2=0.1, c2=1),
                                                         data = df, model = TRUE), silent = TRUE))


    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,2) }
    # if model failed here, stop the whole routine
    if (!is.list(mod1_summary)) {
      message('')
      message('  ',"Warning! Model 1 failed!")
      export_list$plots <- list_plots
      return(export_list)
    }

    # Return fitted values, residuals, n, mean of observed (then copy vector)
    mod1_observed <- df$Tsoil_CV %>% na.omit()
    mod1_predicted <- predict(mod1_summary)
    mod1_resid <- resid(mod1_summary)
    mod1_n <- length(mod1_observed)
    mod1_mean_y <- mean(mod1_observed)

    # Return model summary stats
    mod1_R2 <- (sum((mod1_observed - mod1_mean_y)^2) - sum(mod1_resid^2))/sum((mod1_observed - mod1_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
    mod1_RMSE <- sqrt((sum(mod1_resid^2))/mod1_n)
    mod1_BIAS <- mean(mod1_resid)
    mod1_AI <- 100 - 100*(sum(mod1_resid^2) / sum((abs(mod1_predicted - mod1_mean_y) + abs(mod1_observed - mod1_mean_y))^2))
    mod1_AIC <- broom::glance(mod1_summary)$AIC

    # Return model parameters
    mod1_params <- broom::tidy(mod1_summary) %>%
      dplyr::select(term, estimate) %>%
      tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
      dplyr::mutate(t1 = 110, .after = "b1") %>%
      dplyr::mutate(t2 = 220, .after = "b2") %>%
      dplyr::mutate(n= mod1_n, R2 = mod1_R2, RMSE = mod1_RMSE, BIAS = mod1_BIAS, AI = mod1_AI, AIC = mod1_AIC, model = current_routine)


    df_fitted <- cbind(df, ".fitted" = predict(mod1_summary), ".resid" = resid(mod1_summary))

    seq_DoY_actual <- seq(min(df_fitted$DoY_actual, na.rm=T), max(df_fitted$DoY_actual, na.rm=T), 1)
    seq_.fitted <- fit_DBL_LOGISTIC(x = seq_DoY_actual, f0=mod1_params$f0, a1=mod1_params$a1, b1=mod1_params$b1, t1=mod1_params$t1, c1=mod1_params$c1,
                                    a2=mod1_params$a2, b2=mod1_params$b2, t2=mod1_params$t2, c2=mod1_params$c2)


    df_smooth <- data.frame(cbind("DoY_actual" = seq_DoY_actual, ".fitted" = seq_.fitted))

    # plot 1b
    p1b <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") + geom_line(data = df_smooth, aes(y=.fitted),linewidth=1,color=fitted_double_log_line_color, alpha=0.8) + labs(title=title, subtitle="1st fit using fixed `t`")

    list_plots[[current_routine]]$p1b <- p1b




    # Now redo this fit, but provide allow t1 and t2 to be parameterized
    # First set your model results to NA (helps to catch errors)
    # f0_fixed <- mod1_params$f0

    mod1_summary <- NA
    suppressWarnings(try(mod1_summary<-minpack.lm::nlsLM(Tsoil_CV ~ fit_DBL_LOGISTIC(x=DoY_actual, f0=f0_0, a1=a1_0, b1, t1, c1, a2=a2_0, b2, t2, c2),
                                                         start=list(b1=mod1_params$b1, t1=mod1_params$t1, c1=mod1_params$c1,
                                                                    b2=mod1_params$b2, t2=mod1_params$t2, c2=mod1_params$c2),
                                                         data = df, model = TRUE), silent = TRUE))

    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,3) }
    # if model failed here, stop the whole routine
    if (!is.list(mod1_summary)) {
      message('')
      message('  ',"Warning! Model 1 failed!")
      export_list$plots <- list_plots
      return(export_list)
    }

    # Return fitted values, residuals, n, mean of observed (then copy vector)
    mod1_observed <- df$Tsoil_CV %>% na.omit()
    mod1_predicted <- predict(mod1_summary)
    mod1_resid <- resid(mod1_summary)
    mod1_n <- length(mod1_observed)
    mod1_mean_y <- mean(mod1_observed)


    # Return model summary stats
    mod1_R2 <- (sum((mod1_observed - mod1_mean_y)^2) - sum(mod1_resid^2))/sum((mod1_observed - mod1_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
    mod1_RMSE <- sqrt((sum(mod1_resid^2))/mod1_n)
    mod1_BIAS <- mean(mod1_resid)
    mod1_AI <- 100 - 100*(sum(mod1_resid^2) / sum((abs(mod1_predicted - mod1_mean_y) + abs(mod1_observed - mod1_mean_y))^2))
    mod1_AIC <- broom::glance(mod1_summary)$AIC

    # Return model parameters
    mod1_params <- broom::tidy(mod1_summary) %>%
      dplyr::select(term, estimate) %>%
      tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
      mutate(f0 = f0_0, a1=a1_0, .before=everything()) %>%
      mutate(a2 = a2_0, .before="b2") %>%
      dplyr::mutate(n= mod1_n, R2 = mod1_R2, RMSE = mod1_RMSE, BIAS = mod1_BIAS, AI = mod1_AI, AIC = mod1_AIC, model = current_routine)


    df_fitted <- cbind(df, ".fitted" = predict(mod1_summary), ".resid" = resid(mod1_summary))

    seq_DoY_actual <- seq(min(df_fitted$DoY_actual, na.rm=T), max(df_fitted$DoY_actual, na.rm=T), 1)
    seq_.fitted <- fit_DBL_LOGISTIC(x = seq_DoY_actual, f0=mod1_params$f0, a1=mod1_params$a1, b1=mod1_params$b1, t1=mod1_params$t1, c1=mod1_params$c1,
                                    a2=mod1_params$a2, b2=mod1_params$b2, t2=mod1_params$t2, c2=mod1_params$c2)


    df_smooth <- data.frame(cbind("DoY_actual" = seq_DoY_actual, ".fitted" = seq_.fitted))

    # plot 1c
    p1c <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() + geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") + geom_line(data = df_smooth, aes(y=.fitted),linewidth=1,color=fitted_double_log_line_color, alpha=0.8) + labs(title=title, subtitle="Redo 1st fit using new estimates")



    list_plots[[current_routine]]$p1c <- p1c

    list_data[[current_routine]]$dat <- as_tibble(df_fitted)
    list_data[[current_routine]]$smoothed <- as_tibble(df_smooth)
    list_data[[current_routine]]$params <- mod1_params


    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,4) }


    # Part 2. Fitting beginning and end of year separately

    # peak_fitted <- filter(df_smooth, .fitted ==  max(df_smooth$.fitted) )
    peak_fitted <- filter(df_smooth, DoY_actual == center_DoY)

    if (nrow(peak_fitted) > 1) {
      peak_fitted <- peak_fitted[peak_fitted$DoY_actual==floor(median(peak_fitted$DoY_actual)),]
    } else if (nrow(peak_fitted) == 0) {
      message('')
      message('  ',"Warning! Model 1 failed!")
      export_list$plots <- list_plots
      return(export_list)
    }


    p1d <- p1c + geom_vline(xintercept=peak_fitted$DoY_actual) +
      geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
      labs(title=title, subtitle=paste0("DoY ", peak_fitted$DoY_actual, " ± ", pad_days, "-d"))

    list_plots[[current_routine]]$p1d <- p1d


    # First let's fit our spring data
    f0_mod1 <- list_data$fit1_firstpass$params$f0
    a1_mod1 <- list_data$fit1_firstpass$params$a1
    b1_mod1 <- list_data$fit1_firstpass$params$b1
    c1_mod1 <- list_data$fit1_firstpass$params$c1
    t1_mod1 <- list_data$fit1_firstpass$params$t1
    a2_mod1 <- list_data$fit1_firstpass$params$a2
    b2_mod1 <- list_data$fit1_firstpass$params$b2
    c2_mod1 <- list_data$fit1_firstpass$params$c2
    t2_mod1 <- list_data$fit1_firstpass$params$t2



    # Part 2a. Single logistic fit for spring
    current_routine <- loop_routine[2]

    df_spring <- filter(df, DoY_actual < peak_fitted$DoY_actual+pad_days)

    mod2_spring_summary <- NA
    suppressWarnings(try(mod2_spring_summary <- minpack.lm::nlsLM(Tsoil_CV ~ fit_SGL_LOGISTIC(x=DoY_actual, f0, a1, b1, t1, c1),
                                                                  start=list(f0=f0_mod1, a1=a1_mod1, b1=b1_mod1, t1=t1_mod1, c1=c1_mod1),
                                                                  data = df_spring, model = TRUE), silent = TRUE))

    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,5) }

    # if model succeeds here, keep going
    if (is.list(mod2_spring_summary)) {
      # Return fitted values, residuals, n, mean of observed (then copy vector)
      mod2_spring_observed <- df_spring$Tsoil_CV %>% na.omit()
      mod2_spring_predicted <- predict(mod2_spring_summary)
      mod2_spring_resid <- resid(mod2_spring_summary)
      mod2_spring_n <- length(mod2_spring_observed)
      mod2_spring_mean_y <- mean(mod2_spring_observed)

      # Return model summary stats
      mod2_spring_R2 <- (sum((mod2_spring_observed - mod2_spring_mean_y)^2) - sum(mod2_spring_resid^2))/sum((mod2_spring_observed - mod2_spring_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
      mod2_spring_RMSE <- sqrt((sum(mod2_spring_resid^2))/mod2_spring_n)
      mod2_spring_BIAS <- mean(mod2_spring_resid)
      mod2_spring_AI <- 100 - 100*(sum(mod2_spring_resid^2) / sum((abs(mod2_spring_predicted - mod2_spring_mean_y) + abs(mod2_spring_observed - mod2_spring_mean_y))^2))
      mod2_spring_AIC <- broom::glance(mod2_spring_summary)$AIC

      # Return model parameters
      mod2_spring_params <- broom::tidy(mod2_spring_summary) %>%
        dplyr::select(term, estimate) %>%
        tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
        # dplyr::mutate(t1 = t1_mod1, .after="b1") %>%
        dplyr::mutate(n= mod2_spring_n, R2 = mod2_spring_R2, RMSE = mod2_spring_RMSE,
                      BIAS = mod2_spring_BIAS, AI = mod2_spring_AI, AIC = mod2_spring_AIC, model = current_routine, season = "spring")


      df_spring <- cbind(df_spring, ".fitted" = predict(mod2_spring_summary), ".resid" = resid(mod2_spring_summary))


      seq_DoY_actual_spring <- seq(min(df_spring$DoY_actual, na.rm=T), max(df_spring$DoY_actual, na.rm=T), 1)
      seq_.fitted_spring <- fit_SGL_LOGISTIC(x = seq_DoY_actual_spring,
                                             f0=mod2_spring_params$f0,
                                             a1=mod2_spring_params$a1,
                                             b1=mod2_spring_params$b1,
                                             t1=mod2_spring_params$t1,
                                             c1=mod2_spring_params$c1)


      df_smooth_spring <- data.frame(cbind("DoY_actual" = seq_DoY_actual_spring, ".fitted" = seq_.fitted_spring))


      # plot 2
      p2_spring  <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") +
        geom_line(data = df_smooth_spring, aes(y=.fitted),linewidth=1,color=fitted_spring_line_color, alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        labs(title=title, subtitle=paste0("single logistic fit to 1st half of year"))

      list_plots[[current_routine]]$p2_spring <- p2_spring

      list_data[[current_routine]]$dat <- as_tibble(df_spring)
      list_data[[current_routine]]$smoothed <- as_tibble(df_smooth_spring)
      list_data[[current_routine]]$params <- mod2_spring_params



      # Part 2b. Find critical dates for spring transition
      end_fitted_spring <- tail(df_smooth_spring,1)

      upr_fitted_spring <- max(df_smooth_spring$.fitted)
      lwr_fitted_spring <- min(df_smooth_spring$.fitted)


      df_spring_centered <- df_smooth_spring %>%
        left_join(dplyr::select(df_spring, c(DoY_actual, Tsoil_CV)), by="DoY_actual") %>%
        dplyr::mutate(upr = upr_fitted_spring,
                      lwr = lwr_fitted_spring,
                      Tsoil_CV_std = (Tsoil_CV-lwr)/(upr-lwr),
                      .fitted_ctr_null = (.fitted-lwr)/(upr-lwr))


      p2_threshold_spring <- df_spring_centered %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_hline(yintercept=c(0,1)) +
        geom_point(aes(y= Tsoil_CV_std),size=0.9, color="gray60") +
        geom_line(aes(y=.fitted_ctr_null),size=1,color=fitted_spring_line_color, alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed", color= "purple") +
        labs(title=title, subtitle=paste0("single logistic fit to 1st half of year"))



      tmp <- df_spring_centered$.fitted_ctr < cutoff_threshold

      # test1 <- pracma::circshift(tmp, 2) & pracma::circshift(tmp, 1) & tmp & pracma::circshift(tmp, -1) & pracma::circshift(tmp, -2)
      test1 <- tmp


      # Tsoil_CV_start_test marks the end of the GPP-free season
      # Tsoil_CV_start_test is true if 14 entries of test1 in a row are true followed by 3 false
      xm13 <- pracma::circshift(test1,13)
      xm12 <- pracma::circshift(test1,12)
      xm11 <- pracma::circshift(test1,11)
      xm10 <- pracma::circshift(test1,10)
      xm9 <- pracma::circshift(test1,9)
      xm8 <- pracma::circshift(test1,8)
      xm7 <- pracma::circshift(test1,7)
      xm6 <- pracma::circshift(test1,6)
      xm5 <- pracma::circshift(test1,5)
      xm4 <- pracma::circshift(test1,4)
      xm3 <- pracma::circshift(test1,3) # 3 entries prior
      xm2 <- pracma::circshift(test1,2)
      xm1 <- pracma::circshift(test1,1)
      x0 <- test1
      x1 <- pracma::circshift(test1,-1)
      # x2 <- pracma::circshift(test1,-2)
      # x3 <- pracma::circshift(test1,-3) # 3 entries after
      Tsoil_CV_start_test <- (xm13 & xm12 & xm11 & xm10 & xm9 & xm8 & xm7 & xm6 & xm5 & xm4 & xm3 & xm2 & xm1) &  x0 & (!x1)


      # Define end of current winter (ECS) as the date at which the prior 14 days are BELOW a relative Tsoil_CV threshold while the following 3 days are ABOVE the threshold
      ECS <- df_spring_centered %>%
        cbind("Tsoil_CV_start" = Tsoil_CV_start_test) %>%
        dplyr::filter(., !is.na(Tsoil_CV_start) &
                        Tsoil_CV_start == TRUE) %>%
        dplyr::mutate(lab = "ECS") %>%
        dplyr::select(-Tsoil_CV_start)

      if (nrow(ECS) == 0) {
        ECS <- NULL
        ECS_trim <- NULL

        p2_threshold_spring <- p2_threshold_spring +
          labs(title=title, subtitle=paste0("ECS based on ", cutoff_threshold*100, "% threshold"))

      } else {
        ECS_trim <- dplyr::select(ECS, c(DoY_actual, lab))

        p2_threshold_spring <- p2_threshold_spring +
          geom_point(data= ECS, aes(x=DoY_actual,y=.fitted_ctr_null, fill=factor(lab)), shape=21, color="white", size =4, show.legend = F) +
          labs(title=title, subtitle=paste0("ECS based on ", cutoff_threshold*100, "% threshold")) +

          geom_segment(data=ECS, mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted_ctr_null, color=factor(lab)), show.legend = F) +
          geom_segment(data=ECS, mapping=aes(x=DoY_actual, xend= ((DoY_actual-range(df_spring_centered$DoY_actual,na.rm=T)[1])/2)+range(df_spring_centered$DoY_actual,na.rm=T)[1],
                                             y=.fitted_ctr_null, yend=.fitted_ctr_null+(range(df_spring_centered$.fitted_ctr_null,na.rm=T)[2]/3), color=factor(lab)), show.legend = F) +
          geom_text(data=ECS, mapping=aes(x=((DoY_actual-range(df_spring_centered$DoY_actual,na.rm=T)[1])/2)+range(df_spring_centered$DoY_actual,na.rm=T)[1],
                                          y=.fitted_ctr_null+(range(df_spring_centered$.fitted_ctr_null,na.rm=T)[2]/3), label=DoY_actual, color=factor(lab)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F) +

          scale_color_manual(name = NULL,values = method_colors) +
          scale_fill_manual(name = NULL,values = method_colors) +
          coord_cartesian(ylim=c(range(df_spring_centered$.fitted_ctr_null,na.rm=T)))

      }

      list_plots[[current_routine]]$p2_threshold_spring <- p2_threshold_spring


      # spring_CriticalDates <- rbind(ECS_trim, SFD_trim)
      spring_CriticalDates <- rbind(ECS_trim)


      list_data[[current_routine]]$CriticalDates <- spring_CriticalDates


    } else if (!is.list(mod2_spring_summary) & is.list(mod1_summary)) {
      # if spring model fails, but full model was successful, then try to extract critical dates from the original fit

      # Return fitted values, residuals, n, mean of observed (then copy vector)
      mod2_spring_observed <- df_spring$Tsoil_CV %>% na.omit()

      df_fitted_null <- cbind(df, ".fitted" = predict(mod1_summary), ".resid" = resid(mod1_summary))
      df_fitted_null <- df_spring %>% left_join(df_fitted_null)

      mod2_spring_predicted <- df_fitted_null$.fitted
      mod2_spring_resid <- df_fitted_null$.resid
      mod2_spring_n <- length(df_fitted_null$Tsoil_CV)
      mod2_spring_mean_y <- mean(mod2_spring_observed)

      # Return model summary stats
      mod2_spring_R2 <- (sum((mod2_spring_observed - mod2_spring_mean_y)^2) - sum(mod2_spring_resid^2))/sum((mod2_spring_observed - mod2_spring_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
      mod2_spring_RMSE <- sqrt((sum(mod2_spring_resid^2))/mod2_spring_n)
      mod2_spring_BIAS <- mean(mod2_spring_resid)
      mod2_spring_AI <- 100 - 100*(sum(mod2_spring_resid^2) / sum((abs(mod2_spring_predicted - mod2_spring_mean_y) + abs(mod2_spring_observed - mod2_spring_mean_y))^2))
      mod2_spring_AIC <- broom::glance(mod2_spring_summary)$AIC


      mod2_spring_params <- mod1_params %>% dplyr::select(c(f0, a1, b1, t1, c1, n, R2, RMSE, BIAS, AI, AIC, model)) %>%
        mutate(season = "spring")

      df_spring <- df_fitted_null


      seq_DoY_actual_spring <- seq(min(df_spring$DoY_actual, na.rm=T), max(df_spring$DoY_actual, na.rm=T), 1)
      seq_.fitted_spring <- fit_SGL_LOGISTIC(x = seq_DoY_actual_spring,
                                             f0=mod2_spring_params$f0,
                                             a1=mod2_spring_params$a1,
                                             b1=mod2_spring_params$b1,
                                             t1=mod2_spring_params$t1,
                                             c1=mod2_spring_params$c1)


      df_smooth_spring <- data.frame(cbind("DoY_actual" = seq_DoY_actual_spring, ".fitted" = seq_.fitted_spring))


      # plot 2
      p2_spring  <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") +
        geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color, linetype="dashed", alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        labs(title=title, subtitle=paste0("single logistic fit to 1st half of year"))

      list_plots[[current_routine]]$p2_spring <- p2_spring

      list_data[[current_routine]]$dat <- as_tibble(df_spring)
      list_data[[current_routine]]$smoothed <- as_tibble(df_smooth_spring)
      list_data[[current_routine]]$params <- mod2_spring_params



      end_fitted_spring <- tail(df_smooth_spring,1)

      upr_fitted_spring <- max(df_smooth_spring$.fitted)
      lwr_fitted_spring <- min(df_smooth_spring$.fitted)


      df_spring_centered <- df_smooth_spring %>%
        left_join(dplyr::select(df_spring, c(DoY_actual, Tsoil_CV)), by="DoY_actual") %>%
        dplyr::mutate(upr = upr_fitted_spring,
                      lwr = lwr_fitted_spring,
                      Tsoil_CV_std = (Tsoil_CV-lwr)/(upr-lwr),
                      .fitted_ctr_null = (.fitted-lwr)/(upr-lwr))

      p2_threshold_spring <- df_spring_centered %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_hline(yintercept=c(0,1)) +
        geom_point(aes(y= Tsoil_CV_std),size=0.9, color="gray60") +
        geom_line(aes(y=.fitted_ctr_null),size=1,color=fitted_spring_line_color,linetype="dashed", alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed", color= "purple") +
        labs(title=title, subtitle=paste0("single logistic fit to 1st half of year"))


      tmp <- df_spring_centered$.fitted_ctr < cutoff_threshold
      test1 <- tmp


      # Tsoil_CV_start_test marks the end of the GPP-free season
      # Tsoil_CV_start_test is true if 14 entries of test1 in a row are true followed by 3 false
      xm13 <- pracma::circshift(test1,13)
      xm12 <- pracma::circshift(test1,12)
      xm11 <- pracma::circshift(test1,11)
      xm10 <- pracma::circshift(test1,10)
      xm9 <- pracma::circshift(test1,9)
      xm8 <- pracma::circshift(test1,8)
      xm7 <- pracma::circshift(test1,7)
      xm6 <- pracma::circshift(test1,6)
      xm5 <- pracma::circshift(test1,5)
      xm4 <- pracma::circshift(test1,4)
      xm3 <- pracma::circshift(test1,3) # 3 entries prior
      xm2 <- pracma::circshift(test1,2)
      xm1 <- pracma::circshift(test1,1)
      x0 <- test1
      x1 <- pracma::circshift(test1,-1)
      # x2 <- pracma::circshift(test1,-2)
      # x3 <- pracma::circshift(test1,-3) # 3 entries after
      Tsoil_CV_start_test <- (xm13 & xm12 & xm11 & xm10 & xm9 & xm8 & xm7 & xm6 & xm5 & xm4 & xm3 & xm2 & xm1) &  x0 & (!x1)


      # Define end of current winter (ECS) as the date at which the prior 14 days are BELOW a relative Tsoil_CV threshold while the following 3 days are ABOVE the threshold
      ECS <- df_spring_centered %>%
        cbind("Tsoil_CV_start" = Tsoil_CV_start_test) %>%
        dplyr::filter(., !is.na(Tsoil_CV_start) &
                        Tsoil_CV_start == TRUE) %>%
        dplyr::mutate(lab = "ECS") %>%
        dplyr::select(-Tsoil_CV_start)

      if (nrow(ECS) == 0) {
        ECS <- NULL
        ECS_trim <- NULL

        p2_threshold_spring <- p2_threshold_spring +
          labs(title=title, subtitle=paste0("ECS based on ", cutoff_threshold*100, "% threshold"))

      } else {
        ECS_trim <- dplyr::select(ECS, c(DoY_actual, lab))

        p2_threshold_spring <- p2_threshold_spring +
          geom_point(data= ECS, aes(x=DoY_actual,y=.fitted_ctr_null, fill=factor(lab)), shape=21, color="white", size =4, show.legend = F) +
          labs(title=title, subtitle=paste0("ECS based on ", cutoff_threshold*100, "% threshold")) +

          geom_segment(data=ECS, mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted_ctr_null, color=factor(lab)), show.legend = F) +
          geom_segment(data=ECS, mapping=aes(x=DoY_actual, xend= ((DoY_actual-range(df_spring_centered$DoY_actual,na.rm=T)[1])/2)+range(df_spring_centered$DoY_actual,na.rm=T)[1],
                                             y=.fitted_ctr_null, yend=.fitted_ctr_null+(range(df_spring_centered$.fitted_ctr_null,na.rm=T)[2]/3), color=factor(lab)), show.legend = F) +
          geom_text(data=ECS, mapping=aes(x=((DoY_actual-range(df_spring_centered$DoY_actual,na.rm=T)[1])/2)+range(df_spring_centered$DoY_actual,na.rm=T)[1],
                                          y=.fitted_ctr_null+(range(df_spring_centered$.fitted_ctr_null,na.rm=T)[2]/3), label=DoY_actual, color=factor(lab)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F) +

          scale_color_manual(name = NULL,values = method_colors) +
          scale_fill_manual(name = NULL,values = method_colors) +
          coord_cartesian(ylim=c(range(df_spring_centered$.fitted_ctr_null,na.rm=T)))

      }

      list_plots[[current_routine]]$p2_threshold_spring <- p2_threshold_spring

      # spring_CriticalDates <- rbind(ECS_trim, SFD_trim)
      spring_CriticalDates <- rbind(ECS_trim)

      list_data[[current_routine]]$CriticalDates <- spring_CriticalDates

    } else {
      message('')
      message('  ',"Warning - model 2 spring - failed!")
      list_data[[current_routine]]$CriticalDates <- NULL
      # export_list$model_fits <- list_data
      # export_list$plots <- list_plots
      # return(export_list)
    }






    # Part 2c. Single logistic fit for fall
    current_routine <- loop_routine[3]

    df_fall <- filter(df, DoY_actual > peak_fitted$DoY_actual-pad_days)


    mod2_fall_summary <- NA
    suppressWarnings(try(mod2_fall_summary <- minpack.lm::nlsLM(Tsoil_CV ~ fit_SGL_LOGISTIC(x=DoY_actual, f0, a1, b1, t1, c1),
                                                                start=list(f0=f0_mod1+a2_mod1, a1=-a2_mod1, b1=b2_mod1, t1=t2_mod1, c1=c2_mod1),
                                                                data = df_fall, model = TRUE), silent = TRUE))
    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,6) }

    # if model succeeds here, keep going
    if (is.list(mod2_fall_summary)) {
      # Return fitted values, residuals, n, mean of observed (then copy vector)
      mod2_fall_observed <- df_fall$Tsoil_CV %>% na.omit()
      mod2_fall_predicted <- predict(mod2_fall_summary)
      mod2_fall_resid <- resid(mod2_fall_summary)
      mod2_fall_n <- length(mod2_fall_observed)
      mod2_fall_mean_y <- mean(mod2_fall_observed)

      # Return model summary stats
      mod2_fall_R2 <- (sum((mod2_fall_observed - mod2_fall_mean_y)^2) - sum(mod2_fall_resid^2))/sum((mod2_fall_observed - mod2_fall_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
      mod2_fall_RMSE <- sqrt((sum(mod2_fall_resid^2))/mod2_fall_n)
      mod2_fall_BIAS <- mean(mod2_fall_resid)
      mod2_fall_AI <- 100 - 100*(sum(mod2_fall_resid^2) / sum((abs(mod2_fall_predicted - mod2_fall_mean_y) + abs(mod2_fall_observed - mod2_fall_mean_y))^2))
      mod2_fall_AIC <- broom::glance(mod2_fall_summary)$AIC

      # Return model parameters
      mod2_fall_params <- broom::tidy(mod2_fall_summary) %>%
        dplyr::select(term, estimate) %>%
        tidyr::pivot_wider(names_from = "term", values_from = "estimate") %>%
        # dplyr::mutate(t1=t2_mod1, .after="c1") %>%
        dplyr::mutate(n= mod2_fall_n, R2 = mod2_fall_R2, RMSE = mod2_fall_RMSE,
                      BIAS = mod2_fall_BIAS, AI = mod2_fall_AI, AIC = mod2_fall_AIC, model = current_routine, season = "fall")


      df_fall <- cbind(df_fall, ".fitted" = predict(mod2_fall_summary), ".resid" = resid(mod2_fall_summary))


      seq_DoY_actual_fall <- seq(min(df_fall$DoY_actual, na.rm=T), max(df_fall$DoY_actual, na.rm=T), 1)
      seq_.fitted_fall <- fit_SGL_LOGISTIC(x = seq_DoY_actual_fall,
                                           f0=mod2_fall_params$f0,
                                           a1=mod2_fall_params$a1,
                                           b1=mod2_fall_params$b1,
                                           t1=mod2_fall_params$t1,
                                           c1=mod2_fall_params$c1)


      df_smooth_fall <- data.frame(cbind("DoY_actual" = seq_DoY_actual_fall, ".fitted" = seq_.fitted_fall))


      # plot 2
      p2_fall  <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") +
        # geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color)  +
        geom_line(data = df_smooth_fall, aes(y=.fitted),linewidth=1,color=fitted_fall_line_color, alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        labs(title=title, subtitle=paste0("single logistic fit to 2nd half of year"))

      list_plots[[current_routine]]$p2_fall <- p2_fall

      list_data[[current_routine]]$dat <- as_tibble(df_fall)
      list_data[[current_routine]]$smoothed <- as_tibble(df_smooth_fall)
      list_data[[current_routine]]$params <- mod2_fall_params





      # Part 2d. Find critical dates for fall transition
      end_fitted_fall <- tail(df_smooth_fall,1)

      upr_fitted_fall <- max(df_smooth_fall$.fitted)
      lwr_fitted_fall <- min(df_smooth_fall$.fitted)


      df_fall_centered <- df_smooth_fall %>%
        left_join(dplyr::select(df_fall, c(DoY_actual, Tsoil_CV)), by="DoY_actual") %>%
        dplyr::mutate(upr = upr_fitted_fall,
                      lwr = lwr_fitted_fall,
                      Tsoil_CV_std = (Tsoil_CV-lwr)/(upr-lwr),
                      .fitted_ctr_null = (.fitted-lwr)/(upr-lwr))

      p2_threshold_fall <- df_fall_centered %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_hline(yintercept=c(0,1)) +
        geom_point(aes(y=Tsoil_CV_std),size=0.9, color="gray60") +
        geom_line(aes(y=.fitted_ctr_null),size=1,color=fitted_fall_line_color, alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed", color= "purple") +
        labs(title=title, subtitle=paste0("single logistic fit to 1st half of year"))



      tmp <- df_fall_centered$.fitted_ctr < cutoff_threshold
      test1 <- tmp

      # Tsoil_CV_end_test marks the beginning of the GPP-free season
      # Tsoil_CV_end_test is true if 3 entries of test1 in a row are false and 14 after them are true
      # xm3 <- pracma::circshift(test1,3) # 3 entries prior
      # xm2 <- pracma::circshift(test1,2)
      xm1 <- pracma::circshift(test1,1)
      x0 <- test1
      x1 <- pracma::circshift(test1,-1)
      x2 <- pracma::circshift(test1,-2)
      x3 <- pracma::circshift(test1,-3) # 3 entries after
      x4 <- pracma::circshift(test1,-4)
      x5 <- pracma::circshift(test1,-5)
      x6 <- pracma::circshift(test1,-6)
      x7 <- pracma::circshift(test1,-7)
      x8 <- pracma::circshift(test1,-8)
      x9 <- pracma::circshift(test1,-9)
      x10 <- pracma::circshift(test1,-10)
      x11 <- pracma::circshift(test1,-11)
      x12 <- pracma::circshift(test1,-12)
      x13 <- pracma::circshift(test1,-13)
      Tsoil_CV_end_test <- (!xm1) &  x0 & (x1 & x2 & x3 & x4 & x5 & x6 & x7 & x8 & x9 & x10 & x11 & x12 & x13)



      # Define start of winter (SOW) as the date at which the prior 3 days are ABOVE a relative Tsoil_CV threshold while the following 14 days are BELOW the threshold
      SNS <- df_fall_centered %>%
        mutate("Tsoil_CV_end" = Tsoil_CV_end_test) %>%
        dplyr::filter(., !is.na(Tsoil_CV_end) &
                        Tsoil_CV_end == TRUE) %>%
        dplyr::mutate(lab = "SNS") %>%
        dplyr::select(-Tsoil_CV_end)

      if (nrow(SNS) == 0) {
        SNS <- NULL
        SNS_trim <- NULL

        p2_threshold_fall <- p2_threshold_fall +
          labs(title=title, subtitle=paste0("SNS based on ", cutoff_threshold*100, "% threshold"))

      } else {
        SNS_trim <- dplyr::select(SNS, c(DoY_actual, lab))


        p2_threshold_fall <- p2_threshold_fall +
          geom_point(data= SNS, aes(x=DoY_actual,y=.fitted_ctr_null, fill=factor(lab)), shape=21, color="white", size =4, show.legend = F) +
          labs(title=title, subtitle=paste0("SNS based on ", cutoff_threshold*100, "% threshold")) +

          geom_segment(data=SNS, mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted_ctr_null, color=factor(lab)), show.legend = F) +
          geom_segment(data=SNS, mapping=aes(x=DoY_actual, xend= DoY_actual + ((range(df_fall_centered$DoY_actual,na.rm=T)[2]-DoY_actual)/2),
                                             y=.fitted_ctr_null, yend=.fitted_ctr_null+(range(df_fall_centered$.fitted_ctr_null,na.rm=T)[2]/3), color=factor(lab)), show.legend = F) +
          geom_text(data=SNS, mapping=aes(x=DoY_actual + ((range(df_fall_centered$DoY_actual,na.rm=T)[2]-DoY_actual)/2),
                                          y=.fitted_ctr_null+(range(df_fall_centered$.fitted_ctr_null,na.rm=T)[2]/3), label=DoY_actual, color=factor(lab)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F) +
          scale_color_manual(name = NULL,values = method_colors) +
          scale_fill_manual(name = NULL,values = method_colors) +
          coord_cartesian(ylim=c(range(df_fall_centered$.fitted_ctr_null,na.rm=T)))

      }

      list_plots[[current_routine]]$p2_threshold_fall <- p2_threshold_fall


      # fall_CriticalDates <- rbind(SNS_trim, EFR_trim)
      fall_CriticalDates <- rbind(SNS_trim)

      list_data[[current_routine]]$CriticalDates <- fall_CriticalDates


    } else if (!is.list(mod2_fall_summary) & is.list(mod1_summary)) {
      # if fall model fails, but full model was successful, then try to extract critical dates from the original fit

      # Return fitted values, residuals, n, mean of observed (then copy vector)
      mod2_fall_observed <- df_fall$Tsoil_CV %>% na.omit()

      df_fitted_null <- cbind(df, ".fitted" = predict(mod1_summary), ".resid" = resid(mod1_summary))
      df_fitted_null <- df_fall %>% left_join(df_fitted_null)

      mod2_fall_predicted <- df_fitted_null$.fitted
      mod2_fall_resid <- df_fitted_null$.resid
      mod2_fall_n <- length(df_fitted_null$Tsoil_CV)
      mod2_fall_mean_y <- mean(mod2_fall_observed)

      # Return model summary stats
      mod2_fall_R2 <- (sum((mod2_fall_observed - mod2_fall_mean_y)^2) - sum(mod2_fall_resid^2))/sum((mod2_fall_observed - mod2_fall_mean_y)^2) # R2 calc is from Yang and Noormets (2021)
      mod2_fall_RMSE <- sqrt((sum(mod2_fall_resid^2))/mod2_fall_n)
      mod2_fall_BIAS <- mean(mod2_fall_resid)
      mod2_fall_AI <- 100 - 100*(sum(mod2_fall_resid^2) / sum((abs(mod2_fall_predicted - mod2_fall_mean_y) + abs(mod2_fall_observed - mod2_fall_mean_y))^2))
      mod2_fall_AIC <- broom::glance(mod2_fall_summary)$AIC


      mod2_fall_params <- mod1_params %>%
        mutate(f0 = f0+a2, a2 = -a2) %>% dplyr::select(c(f0, a2, b2, t2, c2, n, R2, RMSE, BIAS, AI, AIC, model)) %>%
        rename(a1 = a2, b1 = b2, c1 = c2, t1 = t2) %>%
        mutate(season = "fall")

      df_fall <- df_fitted_null


      seq_DoY_actual_fall <- seq(min(df_fall$DoY_actual, na.rm=T), max(df_fall$DoY_actual, na.rm=T), 1)
      seq_.fitted_fall <- fit_SGL_LOGISTIC(x = seq_DoY_actual_fall,
                                           f0=mod2_fall_params$f0,
                                           a1=mod2_fall_params$a1,
                                           b1=mod2_fall_params$b1,
                                           t1=mod2_fall_params$t1,
                                           c1=mod2_fall_params$c1)


      df_smooth_fall <- data.frame(cbind("DoY_actual" = seq_DoY_actual_fall, ".fitted" = seq_.fitted_fall))


      # plot 2
      p2_fall  <- df_fitted %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") +
        # geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color)  +
        geom_line(data = df_smooth_fall, aes(y=.fitted),size=1,color=fitted_fall_line_color, linetype="dashed", alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        labs(title=title, subtitle=paste0("single logistic fit to 2nd half of year"))

      list_plots[[current_routine]]$p2_fall <- p2_fall

      list_data[[current_routine]]$dat <- as_tibble(df_fall)
      list_data[[current_routine]]$smoothed <- as_tibble(df_smooth_fall)
      list_data[[current_routine]]$params <- mod2_fall_params



      end_fitted_fall <- tail(df_smooth_fall,1)

      upr_fitted_fall <- max(df_smooth_fall$.fitted)
      lwr_fitted_fall <- min(df_smooth_fall$.fitted)


      df_fall_centered <- df_smooth_fall %>%
        left_join(dplyr::select(df_fall, c(DoY_actual, Tsoil_CV)), by="DoY_actual") %>%
        dplyr::mutate(upr = upr_fitted_fall,
                      lwr = lwr_fitted_fall,
                      Tsoil_CV_std = (Tsoil_CV-lwr)/(upr-lwr),
                      .fitted_ctr_null = (.fitted-lwr)/(upr-lwr))

      p2_threshold_fall <- df_fall_centered %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
        geom_hline(yintercept=c(0,1)) +
        geom_point(aes(y=Tsoil_CV_std),size=0.9, color="gray60") +
        geom_line(aes(y=.fitted_ctr_null),size=1,color=fitted_fall_line_color, linetype="dashed", alpha=0.8)  +
        geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed") +
        geom_hline(yintercept=cutoff_threshold, linetype="dashed", color= "purple") +
        labs(title=title, subtitle=paste0("single logistic fit to 1st half of year"))



      tmp <- df_fall_centered$.fitted_ctr < cutoff_threshold

      # test1 <- pracma::circshift(tmp, 2) & pracma::circshift(tmp, 1) & tmp & pracma::circshift(tmp, -1) & pracma::circshift(tmp, -2)
      test1 <- tmp

      # Tsoil_CV_end_test marks the beginning of the GPP-free season
      # Tsoil_CV_end_test is true if 3 entries of test1 in a row are false and 14 after them are true
      # xm3 <- pracma::circshift(test1,3) # 3 entries prior
      # xm2 <- pracma::circshift(test1,2)
      xm1 <- pracma::circshift(test1,1)
      x0 <- test1
      x1 <- pracma::circshift(test1,-1)
      x2 <- pracma::circshift(test1,-2)
      x3 <- pracma::circshift(test1,-3) # 3 entries after
      x4 <- pracma::circshift(test1,-4)
      x5 <- pracma::circshift(test1,-5)
      x6 <- pracma::circshift(test1,-6)
      x7 <- pracma::circshift(test1,-7)
      x8 <- pracma::circshift(test1,-8)
      x9 <- pracma::circshift(test1,-9)
      x10 <- pracma::circshift(test1,-10)
      x11 <- pracma::circshift(test1,-11)
      x12 <- pracma::circshift(test1,-12)
      x13 <- pracma::circshift(test1,-13)
      Tsoil_CV_end_test <- (!xm1) &  x0 & (x1 & x2 & x3 & x4 & x5 & x6 & x7 & x8 & x9 & x10 & x11 & x12 & x13)



      # Define start of winter (SOW) as the date at which the prior 3 days are ABOVE a relative Tsoil_CV threshold while the following 14 days are BELOW the threshold
      SNS <- df_fall_centered %>%
        cbind("Tsoil_CV_end" = Tsoil_CV_end_test) %>%
        dplyr::filter(., !is.na(Tsoil_CV_end) &
                        Tsoil_CV_end == TRUE) %>%
        dplyr::mutate(lab = "SNS") %>%
        dplyr::select(-Tsoil_CV_end)

      if (nrow(SNS) == 0) {
        SNS <- NULL
        SNS_trim <- NULL

        p2_threshold_fall <- p2_threshold_fall +
          labs(title=title, subtitle=paste0("SNS based on ", cutoff_threshold*100, "% threshold"))

      } else {
        SNS_trim <- dplyr::select(SNS, c(DoY_actual, lab))


        p2_threshold_fall <- p2_threshold_fall +
          geom_point(data= SNS, aes(x=DoY_actual,y=.fitted_ctr_null, fill=factor(lab)), shape=21, color="white", size =4, show.legend = F) +
          labs(title=title, subtitle=paste0("SNS based on ", cutoff_threshold*100, "% threshold")) +

          geom_segment(data=SNS, mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted_ctr_null, color=factor(lab)), show.legend = F) +
          geom_segment(data=SNS, mapping=aes(x=DoY_actual, xend= ((DoY_actual-range(df_fall_centered$DoY_actual,na.rm=T)[1])/2)+range(df_fall_centered$DoY_actual,na.rm=T)[1],
                                             y=.fitted_ctr_null, yend=.fitted_ctr_null+(range(df_fall_centered$.fitted_ctr_null,na.rm=T)[2]/3), color=factor(lab)), show.legend = F) +
          geom_text(data=SNS, mapping=aes(x=((DoY_actual-range(df_fall_centered$DoY_actual,na.rm=T)[1])/2)+range(df_fall_centered$DoY_actual,na.rm=T)[1],
                                          y=.fitted_ctr_null+(range(df_fall_centered$.fitted_ctr_null,na.rm=T)[2]/3), label=DoY_actual, color=factor(lab)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F) +

          scale_color_manual(name = NULL,values = method_colors) +
          scale_fill_manual(name = NULL,values = method_colors) +
          coord_cartesian(ylim=c(range(df_fall_centered$.fitted_ctr_null,na.rm=T)))

      }

      list_plots[[current_routine]]$p2_threshold_fall <- p2_threshold_fall


      # fall_CriticalDates <- rbind(SNS_trim, EFR_trim)
      fall_CriticalDates <- rbind(SNS_trim)


      list_data[[current_routine]]$CriticalDates <- fall_CriticalDates

    } else {
      message('')
      message('  ',"Warning - model 2 fall - failed!")
      list_data[[current_routine]]$CriticalDates <- NULL
      # export_list$model_fits <- list_data
      # export_list$plots <- list_plots
      # return(export_list)
    }

    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,7) }

    CritDates <- rbind(list_data$fit2_spring$CriticalDates, list_data$fit3_fall$CriticalDates)

    if (!is.null(CritDates)) {

      CritDates <- CritDates %>% arrange(DoY_actual)
    }


    list_data$final$CritDates <- CritDates


    # plot p2
    p2  <- df %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
      geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") +
      geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
      labs(title=title, subtitle=paste0("DoY ", peak_fitted$DoY_actual, " ± ", pad_days, "-d")) +
      scale_color_manual(name = NULL,values = method_colors) +
      scale_fill_manual(name = NULL,values = method_colors)

    if (is.list(mod2_spring_summary) | is.list(mod1_summary)) p2  <- p2 + geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color, alpha=0.8)
    if (is.list(mod2_fall_summary) | is.list(mod1_summary)) p2  <- p2 + geom_line(data = df_smooth_fall, aes(y=.fitted),size=1,color=fitted_fall_line_color, alpha=0.8)

    # plot p2_all
    p2_all  <- df %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
      geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") +
      geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
      labs(title=title, subtitle=paste0("DoY ", peak_fitted$DoY_actual, " ± ", pad_days, "-d")) +
      scale_color_manual(name = NULL,values = method_colors) +
      scale_fill_manual(name = NULL,values = method_colors)

    if (is.list(mod1_summary)) p2_all  <- p2_all + geom_line(data = df_smooth, aes(y=.fitted),size=1,color=fitted_double_log_line_color, alpha=0.8)
    if (is.list(mod2_spring_summary) | is.list(mod1_summary)) p2_all  <- p2_all + geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color, alpha=0.8)
    if (is.list(mod2_fall_summary) | is.list(mod1_summary)) p2_all  <- p2_all + geom_line(data = df_smooth_fall, aes(y=.fitted),size=1,color=fitted_fall_line_color, alpha=0.8)


    # plot p2_CritDates
    p2_CritDates <- df %>% ggplot(aes(x=DoY_actual)) + theme_pheno() +
      geom_point(aes(y=Tsoil_CV),size=0.9, color="gray60") +
      geom_vline(xintercept=c(peak_fitted$DoY_actual-pad_days, peak_fitted$DoY_actual, peak_fitted$DoY_actual+pad_days), linetype="dashed") +
      labs(title=title, subtitle=paste0("Final transition dates")) +
      scale_color_manual(name = NULL,values = method_colors) +
      scale_fill_manual(name = NULL,values = method_colors)


    xlims <- range(df$DoY_actual,na.rm=T)
    ylims <- range(df$Tsoil_CV,na.rm=T)

    if (is.list(mod1_summary)) p2_CritDates  <- p2_CritDates + geom_line(data = df_smooth, aes(y=.fitted),size=1,color=fitted_double_log_line_color, alpha=0.8)
    if (is.list(mod2_spring_summary) | is.list(mod1_summary)) p2_CritDates  <- p2_CritDates + geom_line(data = df_smooth_spring, aes(y=.fitted),size=1,color=fitted_spring_line_color, alpha=0.8)
    if (is.list(mod2_fall_summary) | is.list(mod1_summary)) p2_CritDates  <- p2_CritDates + geom_line(data = df_smooth_fall, aes(y=.fitted),size=1,color=fitted_fall_line_color, alpha=0.8)


    if (any(CritDates$lab %in% "ECS")) {
      p2_CritDates  <- p2_CritDates + geom_point(data= filter(left_join(CritDates, df_smooth_spring, by="DoY_actual"), lab %in% c("ECS")), aes(x=DoY_actual,y=.fitted,fill=factor(lab)), shape=21, color="white", size = 4) +
        coord_cartesian(xlim=xlims, ylim=ylims) +
        geom_segment(data=filter(left_join(CritDates, df_smooth_spring, by="DoY_actual"), lab %in% c("ECS")),
                     mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) +
        geom_segment(data=filter(left_join(CritDates, df_smooth_spring, by="DoY_actual"), lab %in% c("ECS")),
                     mapping=aes(x=DoY_actual, xend= ((DoY_actual-xlims[1])/2)+xlims[1],
                                 y=.fitted, yend=.fitted+(ylims[2]/3), color=factor(lab)), show.legend = F) +
        geom_text(data=filter(left_join(CritDates, df_smooth_spring, by="DoY_actual"), lab %in% c("ECS")),
                  mapping=aes(x=((DoY_actual-xlims[1])/2)+xlims[1], y=.fitted+(ylims[2]/3), label=DoY_actual, color=factor(lab)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F)
    }

    if (any(CritDates$lab %in% "SNS")) {
      p2_CritDates  <- p2_CritDates + geom_point(data= filter(left_join(CritDates, df_smooth_fall, by="DoY_actual"), lab %in% c("SNS")), aes(x=DoY_actual,y=.fitted,fill=factor(lab)), shape=21, color="white", size = 4)  +
        coord_cartesian(xlim=xlims, ylim=ylims) +
        geom_segment(data=filter(left_join(CritDates, df_smooth_fall, by="DoY_actual"), lab %in% c("SNS")),
                     mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) +
        geom_segment(data=filter(left_join(CritDates, df_smooth_fall, by="DoY_actual"), lab %in% c("SNS")),
                     mapping=aes(x=DoY_actual, xend=DoY_actual+((xlims[2]-DoY_actual)/2),
                                 y=.fitted, yend=.fitted+(ylims[2]/3), color=factor(lab)), show.legend = F) +
        geom_text(data=filter(left_join(CritDates, df_smooth_fall, by="DoY_actual"), lab %in% c("SNS")),
                  mapping=aes(x=DoY_actual+((xlims[2]-DoY_actual)/2), y=.fitted+(ylims[2]/3), label=DoY_actual, color=factor(lab)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F)
    }


    list_plots[["final"]]$p2 <- p2
    list_plots[["final"]]$p2_all <- p2_all
    # list_plots[["final"]]$p2_derivs <- p2_derivs
    list_plots[["final"]]$p2_CritDates <- p2_CritDates




    # Step up progress bar
    if (!silence) { setTxtProgressBar(pb,8)
      message('')
      message('  ',"Function complete!")
    }

    export_list$model_fits <- list_data
    export_list$plots <- list_plots
    return(export_list)

  } # end DblLogisticFun_TsoilCV

  ##+ MovingWindowFun: Function that samples Tsoil CV data over moving window
  MovingWindowFun <- function(x) {
    process_year <- years_of_record[x]

    tryCatch(
      expr = {
        Sys.sleep(0.1)
        # c("#8B8878", "#00CDCD", "#FF3030", "#D6302D")Determine the dates to trim your dataset by
        trim_dates <- final_dat %>%
          dplyr::filter(., Year == process_year) %>%
          dplyr::filter(., DoY == center_DoY) %>%
          dplyr::summarize(start = as.Date(date) - ((366/2) + buffer_days), # if buffer_days = 45 & center_DoY = 190, the start date will be -38 days into the previous year
                           end = as.Date(date) + ((366/2) + buffer_days)) # if buffer_days = 45 & center_DoY = 190, the end date will be +52 days into the following year

        if (nrow(trim_dates) == 0) next

        # Subset dat by trim dates and calculate a revised column for cumu.DoY (after dropping the old one)
        dat_byYear <- final_dat %>%
          mutate(date = as.Date(date)) %>%
          dplyr::filter(., date >= trim_dates$start & date < trim_dates$end) %>%
          dplyr::mutate(cumu.DoY = seq_len(nrow(.)),
                        fracyr = Year + ifelse(leap_year(Year), DoY/366, DoY/365),
                        fracyr_null = ConvertToFracyr(date, process_year), .after=date)

        dat_byYear <- dat_byYear %>%
          mutate(process_year = process_year, .before=everything()) %>%
          # Add a new column that represents Day of Year for a given process_year, but treats previous year's data as negative dates, and subsequent year's data as DoY + 365/366
          dplyr::mutate(DoY_actual = ifelse(process_year == Year, DoY, ifelse(process_year<Year & leap_year(process_year), 366+DoY,
                                                                              ifelse(process_year<Year & !leap_year(process_year), 365+DoY,
                                                                                     ifelse(process_year>Year & leap_year(Year), DoY-366, DoY-365)))), .after=DoY )

        # Convert NaNs to NA
        dat_byYear[sapply(dat_byYear, is.nan)] <- NA

        # Make sure POSIX columns are formatted to Dates
        dat_byYear$date <- as.Date(dat_byYear$date)

        return(dat_byYear)

        rm(dat_byYear, trim_dates)

      },
      # If loop fails for a particular year,
      error = function(e){
        # message("")
        # message("    * ERROR on process year: ", process_year)
        # message("      (NAs will be assigned to data during missing years)")
        # message("")
        # print(e)
      }
    )

  } # end MovingWindowFun

  message('\nStarting TsoilCV_Wrapped...\n')


  fitted_double_log_line_color <- "#E8601C"
  fitted_spring_line_color <- "#332288"
  fitted_fall_line_color <- "#009988"

  method_colors <- c(fitted_spring_line_color, fitted_fall_line_color)
  names(method_colors) <- c("ECS", "SNS")


  ### Part 2. Use moving window to calculate Tsoil CV ---------------
  # Create new timestamp variables in your dataset
  df <- dat0 %>%
    mutate(Tsoil_K = Tsoil + 273.15, .after = "Tsoil") %>%
    # Add site ancillary information
    mutate(db_site = .env$db_site,
           db = substr(x = .env$db_site, start = 1, stop = 3),
           site = str_remove(db_site, paste0(db, "_")),
           .before = everything())

  # Make sure k_POSIXdate_plotting is formatted as a date
  df$date <- as.Date(df$date)

  start_date <- df %>% arrange(date, Hour) %>% head(1) %>% pull(date)
  end_date <- df %>% arrange(date, Hour) %>% tail(1) %>% pull(date)


  time_stamped_df <- tibble(date = seq.Date(from=start_date, to=end_date, by="1 day")) %>%
    mutate(cumu.DoY = 1:nrow(.))

  no_days <- tail(time_stamped_df$cumu.DoY,1)

  if (sum(!is.na(df$Tsoil_K)) == 0) {
    message(''); message('  ', 'Insufficient data, halting routine'); next
  }

  message('\n  ', 'Analyzing data using a ', window, "-d moving window:\n")



  # Use lapply() or pblapply() to replace your looping routine. Instead you'll "loop" through every element in X and apply the function 'moving_window_fn'
  looped_data_asList <- pbapply::pblapply(X = seq(length.out = no_days, by=1), FUN = TsoilCVFun)

  # Bind your list data into a single dataframe
  final_loop_dat <- looped_data_asList %>%
    bind_rows(.id = "index")

  if (nrow(final_loop_dat) == 0 ) {
    message(''); message('  ', 'Insufficient data, halting routine'); stop()
  }

  final_loop_dat <- final_loop_dat %>% dplyr::select(-index) %>%
    as_tibble()

  final_dat <- time_stamped_df %>%
    dplyr::select(-cumu.DoY) %>%
    left_join(final_loop_dat, by = "date") %>%
    mutate(Year = lubridate::year(date),
           DoY = lubridate::yday(date),
           day = lubridate::day(date),
           month = lubridate::month(date)) %>%
    mutate(water_year = ifelse(month >= 10, Year + 1, Year),
           fracyr_null_WY = ConvertToFracyr(date, water_year))



  # Store your data in a list
  list_DecouplingData_byWaterYear_AllSites <- list()
  list_DecouplingData_byProcessYear_AllSites <- list()
  list_CritDates_bySite <- list()
  list_SummaryData_bySite <- list()


  lst_bySiteYear_CritDates_All <- list()
  lst_bySiteYear_fitted_All <- list()
  lst_bySiteYear_smoothed_All <- list()
  lst_bySiteYear_params_All <- list()

  lst_bySiteYear_fitted_spring <- list()
  lst_bySiteYear_smoothed_spring <- list()
  lst_bySiteYear_params_spring <- list()

  lst_bySiteYear_fitted_fall <- list()
  lst_bySiteYear_smoothed_fall <- list()
  lst_bySiteYear_params_fall <- list()

  lst_bySiteYear_CritDates_forExport <- list()
  lst_bySiteYear_params_forExport <- list()
  lst_bySiteYear_predicted_forExport <- list()

  years_of_record <- sort(unique(final_dat$Year))


  message(''); message('  ', 'Adding buffer days to each process year at current site')
  ### Part 3. Sample Tsoil CV for each process year -----------------------


  # Use lapply() or pblapply() to replace your looping routine. Instead you'll "loop" through every element in X and apply the function 'MovingWindowFun'
  looped_data_asList <- pbapply::pblapply(X = seq_along(years_of_record), FUN = MovingWindowFun)

  # Bind your list data into a single dataframe
  final_loop_dat <- looped_data_asList %>%
    bind_rows(.id = "index")


  if (nrow(final_loop_dat) == 0) next

  final_loop_dat <- final_loop_dat %>% dplyr::select(-index) %>%
    as_tibble()

  # Part 4. Fit double logistic model to Tsoil CV in individual years -------------------------------------
  message('\n   ','Running double logistic models over individual years\n')


  # Create empty lists to store data for each year
  lst_byYear_params <- list()
  lst_byYear_predicted <- list()
  lst_byYear_smoothed <- list()
  lst_byYear_CritDates_DerivOnly <- list()
  lst_byYear_CritDates_ThreshOnly <- list()
  lst_byYear_CritDates_All <- list()
  lst_byYear_Plots <- list()

  # Pick out individual years for this site
  years_of_record <- unique(final_loop_dat$process_year)

  # Store your plots in an empty list here
  model_plots_AllYears <- list()

  # Store your model results in an empty list here
  model_results_AllYears <- list()


  k <- 1
  for (k in 1:length(years_of_record)) { # begin year loop #1 (model fits)

    # Set k to the current process year (given as position within the years_of_record vector, not the actual year)
    process_year <- years_of_record[k]

    df_byYear <- final_loop_dat[final_loop_dat$process_year %in% process_year,]  %>% filter(!is.na(Tsoil_CV))

    if (nrow(df_byYear)<20) {
      message('     ','No Tsoil_CV for year (', process_year, "); Moving to next year...")
      next()
    }

    message('     ','Analyzing process_year: ', process_year)

    model_results_byYear <- NA
    model_results_byYear <- suppressMessages(try(
      DblLogisticFun_TsoilCV(dat = df_byYear, y_col = "Tsoil_CV", DoY_col = "DoY_actual", title =  paste0(process_year),
                             pad_days = pad_days, center_DoY = center_DoY, cutoff_threshold = cutoff_threshold,
                             method_colors = method_colors, fitted_double_log_line_color = fitted_double_log_line_color, fitted_spring_line_color = fitted_spring_line_color,
                             fitted_fall_line_color = fitted_fall_line_color), silent = F))

    model_plots_AllYears[[db_site]]$`initial fit results by site year`[[as.character(process_year)]] <- model_results_byYear$plots

    model_results_AllYears$CritDates[[as.character(process_year)]] <- model_results_byYear$model_fits$final$CritDates

    model_results_AllYears$fit1_firstpass$dat[[as.character(process_year)]] <- model_results_byYear$model_fits$fit1_firstpass$dat
    model_results_AllYears$fit1_firstpass$params[[as.character(process_year)]] <- model_results_byYear$model_fits$fit1_firstpass$params
    model_results_AllYears$fit1_firstpass$smoothed[[as.character(process_year)]] <- model_results_byYear$model_fits$fit1_firstpass$smoothed

    model_results_AllYears$fit2_spring$dat[[as.character(process_year)]] <- model_results_byYear$model_fits$fit2_spring$dat
    model_results_AllYears$fit2_spring$params[[as.character(process_year)]] <- model_results_byYear$model_fits$fit2_spring$params
    model_results_AllYears$fit2_spring$smoothed[[as.character(process_year)]] <- model_results_byYear$model_fits$fit2_spring$smoothed

    model_results_AllYears$fit3_fall$dat[[as.character(process_year)]] <- model_results_byYear$model_fits$fit3_fall$dat
    model_results_AllYears$fit3_fall$params[[as.character(process_year)]] <- model_results_byYear$model_fits$fit3_fall$params
    model_results_AllYears$fit3_fall$smoothed[[as.character(process_year)]] <- model_results_byYear$model_fits$fit3_fall$smoothed

    rm(model_results_byYear)


  } # end year loop #1 (model fits)

  message('\n   ', 'Retrieiving diagnostic plots...\n')

  diag_plots_final <- tibble(lists = model_plots_AllYears[[db_site]]$`initial fit results by site year`) %>%
    mutate(yr = row_number()) %>%
    unnest_longer(lists, indices_to = "fits") %>%
    unnest_longer(lists, indices_to = "plots")



  plot_years <- as.numeric(names(model_plots_AllYears[[db_site]]$`initial fit results by site year`))

  no_facet_years <- length(plot_years)

  diag_plots_by_year <- list()
  diag_plots_by_year_multipanel <- list()

  ii <- 1
  for (ii in 1:no_facet_years) {

    current_plot_year <- plot_years[[ii]]
    # diag_plots_by_year[[ii]]

    diag_plots_1 <- diag_plots_final %>% filter(yr == ii)

    total_plots <- nrow(diag_plots_1)

    # Set number of columns and rows for your facetted plot
    nrow <- 3
    ncol <- 3

    no_diag_plots <- total_plots
    no_diag_facets <- nrow * ncol
    no_diag_pages <- ceiling(no_diag_plots/no_diag_facets)

    jj <- 1
    for (jj in 1:total_plots) {

      diag_plots_by_year[[as.character(current_plot_year)]][[as.character(jj)]] <- diag_plots_1[[jj,1]][[1]]

    }

    # Set number of columns and rows for your facetted plot
    nrow <- 3
    ncol <- 3

    no_plots <- total_plots
    no_facets <- nrow * ncol
    no_pages <- ceiling(no_plots/no_facets)

    diag_plots_by_year_facets <- list()


    kk <- 1
    if (no_plots < no_facets) {
      diag_plots_by_year_facets[[as.character(kk)]] <- wrap_elements(wrap_plots(diag_plots_by_year[[as.character(current_plot_year)]], nrow = nrow, ncol = ncol)) #+ ggSiteTitle2(site.info) + theme_pheno()
    } else {
      if (no_pages == 2) {
        for (kk in 1:no_pages) {

          if (kk == 1) {
            diag_plots_by_year_facets[[as.character(kk)]] <- wrap_elements(wrap_plots(diag_plots_by_year[[as.character(current_plot_year)]][1:no_facets], nrow = nrow, ncol = ncol)) #+ ggSiteTitle2(site.info) + theme_pheno()
          }

          if (kk == 2) {
            diag_plots_by_year_facets[[as.character(kk)]] <- wrap_elements(wrap_plots(diag_plots_by_year[[as.character(current_plot_year)]][seq(no_facets+1,no_plots)], nrow = nrow, ncol = ncol)) #+ ggSiteTitle2(site.info) + theme_pheno()
          }

        }
      }
    }



    MAIN_LIST$plots$diagnostics[[as.character(current_plot_year)]] <- diag_plots_by_year_facets

    class(diag_plots_by_year_facets) <- c("arrangelist", class(diag_plots_by_year_facets))
    rm(kk)

    diag_plots_by_year_multipanel[[as.character(current_plot_year)]] <- diag_plots_by_year_facets

  } # END LOOP THRU FACET YEARS





  if (!is.null(plot_export_path)) {
    message('')
    message('    ', 'Exporting Tsoil CV plot (1/2): ')

    pdf(paste0(plot_export_path, "TsoilCV_method/1_diagnostic plots by site", "/", sprintf("%s_%s_%s", db, site, paste0("Tsoil CV fit diagnostics.pdf") )),
        width = 12, height = 9)
    invisible(lapply(unlist(diag_plots_by_year_multipanel, recursive=FALSE), print))
    dev.off()
  }





  if (nrow(bind_rows(model_results_AllYears$CritDates, .id = "process_year")) > 0) {
    # Create empty dataframe that contains all dates from start to finish in sequence
    dates_df <- final_loop_dat %>%
      dplyr::select(date, process_year) %>%
      group_by(process_year) %>%
      summarize(start_date = head(date,1),
                end_date = tail(date,1),
                date = list(seq(lubridate::ymd(start_date),
                                lubridate::ymd(end_date), by = "1 day")), .groups="keep") %>%
      dplyr::select(!c(start_date, end_date)) %>%
      tidyr::unnest(date) %>%
      dplyr::mutate(DoY = lubridate::yday(date),
                    Year = lubridate::year(date),
                    DoY_actual = ifelse(process_year == Year, DoY, ifelse(process_year<Year & leap_year(process_year), 366+DoY,
                                                                          ifelse(process_year<Year & !leap_year(process_year), 365+DoY,
                                                                                 ifelse(process_year>Year & leap_year(Year), DoY-366, DoY-365)))), .after=DoY ) %>%
      dplyr::select(-c(Year, DoY))

    CritDates_AllYears <- bind_rows(model_results_AllYears$CritDates, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dates_df, by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual")
  }



  if (nrow(bind_rows(model_results_AllYears$fit1_firstpass$dat, .id = "process_year")) > 0) {
    DblLog_fitted_AllYears <- bind_rows(model_results_AllYears$fit1_firstpass$dat, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dates_df, by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual")
  }

  if (nrow(bind_rows(model_results_AllYears$fit1_firstpass$smoothed, .id = "process_year")) > 0) {
    DblLog_smoothed_AllYears <- bind_rows(model_results_AllYears$fit1_firstpass$smoothed, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dates_df, by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>%
      left_join(dplyr::select(DblLog_fitted_AllYears, c(process_year, DoY_actual, Tsoil_CV)), by = c("process_year", "DoY_actual")) %>%
      relocate(Tsoil_CV, .after = "date")
  }

  if (nrow(bind_rows(model_results_AllYears$fit1_firstpass$params, .id = "process_year")) > 0) {
    DblLog_params_AllYears <- bind_rows(model_results_AllYears$fit1_firstpass$params, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year))
  }


  if (nrow(bind_rows(model_results_AllYears$fit2_spring$dat, .id = "process_year")) > 0) {
    spring_fitted_AllYears <- bind_rows(model_results_AllYears$fit2_spring$dat, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(final_loop_dat, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual")
  }

  if (nrow(bind_rows(model_results_AllYears$fit2_spring$smoothed, .id = "process_year")) > 0) {
    spring_smoothed_AllYears <- bind_rows(model_results_AllYears$fit2_spring$smoothed, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(final_loop_dat, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>%
      left_join(dplyr::select(spring_fitted_AllYears, c(process_year, DoY_actual, Tsoil_CV)), by = c("process_year", "DoY_actual")) %>%
      relocate(Tsoil_CV, .after = "date")
  }

  if (nrow(bind_rows(model_results_AllYears$fit2_spring$params, .id = "process_year")) > 0) {
    spring_params_AllYears <- bind_rows(model_results_AllYears$fit2_spring$params, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year))
  }




  if (nrow(bind_rows(model_results_AllYears$fit3_fall$dat, .id = "process_year")) > 0) {
    fall_fitted_AllYears <- bind_rows(model_results_AllYears$fit3_fall$dat, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(final_loop_dat, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual")
  }

  if (nrow(bind_rows(model_results_AllYears$fit3_fall$smoothed, .id = "process_year")) > 0) {
    fall_smoothed_AllYears <- bind_rows(model_results_AllYears$fit3_fall$smoothed, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year)) %>%
      left_join(dplyr::select(final_loop_dat, c(process_year, DoY_actual, date)), by=c("process_year", "DoY_actual")) %>%
      relocate(date, .after = "DoY_actual") %>%
      left_join(dplyr::select(fall_fitted_AllYears, c(process_year, DoY_actual, Tsoil_CV)), by = c("process_year", "DoY_actual")) %>%
      relocate(Tsoil_CV, .after = "date")
  }

  if (nrow(bind_rows(model_results_AllYears$fit3_fall$params, .id = "process_year")) > 0) {
    fall_params_AllYears <- bind_rows(model_results_AllYears$fit3_fall$params, .id = "process_year") %>%
      mutate(db_site=db_site, .before=everything()) %>%
      mutate(process_year = as.numeric(process_year))
  }


  spring_CritDates_AllYears <- filter(CritDates_AllYears, lab %in% c("ECS")) %>%
    left_join(dplyr::select(spring_smoothed_AllYears, c(process_year, DoY_actual, .fitted)), by = c("process_year", "DoY_actual"))

  fall_CritDates_AllYears <- filter(CritDates_AllYears, lab %in% c("SNS")) %>%
    left_join(dplyr::select(fall_smoothed_AllYears, c(process_year, DoY_actual, .fitted)), by = c("process_year", "DoY_actual"))



  lst_bySiteYear_CritDates_All[[db_site]] <- CritDates_AllYears

  lst_bySiteYear_fitted_All[[db_site]] <- DblLog_fitted_AllYears
  lst_bySiteYear_smoothed_All[[db_site]] <- DblLog_smoothed_AllYears
  lst_bySiteYear_params_All[[db_site]] <- DblLog_params_AllYears

  lst_bySiteYear_fitted_spring[[db_site]] <- spring_fitted_AllYears
  lst_bySiteYear_smoothed_spring[[db_site]] <- spring_smoothed_AllYears
  lst_bySiteYear_params_spring[[db_site]] <- spring_params_AllYears

  lst_bySiteYear_fitted_fall[[db_site]] <- fall_fitted_AllYears
  lst_bySiteYear_smoothed_fall[[db_site]] <- fall_smoothed_AllYears
  lst_bySiteYear_params_fall[[db_site]] <- fall_params_AllYears

  bySiteYear_params_forExport <- rbind(lst_bySiteYear_params_spring[[db_site]], lst_bySiteYear_params_fall[[db_site]]) %>% arrange(process_year, model)

  spr_tmp <- spring_smoothed_AllYears %>%
    rename(.fitted_spr = .fitted) %>%
    dplyr::select(!c(Tsoil_CV))

  fall_tmp <- fall_smoothed_AllYears %>%
    rename(.fitted_fall = .fitted) %>%
    dplyr::select(!c(Tsoil_CV))

  bySiteYear_predicted_forExport <- DblLog_smoothed_AllYears %>%
    dplyr::select(!c(.fitted)) %>%
    left_join(spr_tmp, by = c("db_site", "process_year", "DoY_actual", "date")) %>%
    left_join(fall_tmp, by = c("db_site", "process_year", "DoY_actual", "date"))



  lst_bySiteYear_CritDates_forExport[[db_site]] <- lst_bySiteYear_CritDates_All[[db_site]]
  lst_bySiteYear_params_forExport[[db_site]] <- bySiteYear_params_forExport
  lst_bySiteYear_predicted_forExport[[db_site]] <- bySiteYear_predicted_forExport



  # Part 5. Export files for individual sites---------------------------------------------
  if (!is.null(df_export_path)) {
    outfile_i <- sprintf('%s_%s_%s_%s', db, site, "TsoilCV", "DoubleLog_CritDates.txt")
    outfile_j <- sprintf('%s_%s_%s_%s', db, site, "TsoilCV", "DoubleLog_Params.txt")
    outfile_k <- sprintf('%s_%s_%s_%s', db, site, "TsoilCV", "DoubleLog_Predicted.txt")


    tryCatch(expr = {
      write.table(lst_bySiteYear_CritDates_forExport[[db_site]], file = paste0(df_export_path, "TsoilCV_method/1_Site-specific Tsoil_CV CritDates/", outfile_i),
                  sep = "\t", row.names = FALSE,
                  col.names = TRUE,
                  append = FALSE)
    },error=function(err) NA)


    tryCatch(expr = {
      write.table(lst_bySiteYear_params_forExport[[db_site]], file = paste0(df_export_path, "TsoilCV_method/2_Site-specific model parameters/", outfile_j),
                  sep = "\t", row.names = FALSE,
                  col.names = TRUE,
                  append = FALSE)
    },error=function(err) NA)


    tryCatch(expr = {
      write.table(lst_bySiteYear_predicted_forExport[[db_site]], file = paste0(df_export_path, "TsoilCV_method/3_Site-specific double logistic fit data/", outfile_k),
                  sep = "\t", row.names = FALSE,
                  col.names = TRUE,
                  append = FALSE)
    },error=function(err) NA)


    rm(outfile_i, outfile_j, outfile_k)

  }  # END IF EXPORT FILES

  ###+ Store data to a list
  MAIN_LIST$data$CritDates <- lst_bySiteYear_CritDates_forExport[[db_site]]
  MAIN_LIST$data$parameters <- lst_bySiteYear_params_forExport[[db_site]]
  MAIN_LIST$data$predicted <- lst_bySiteYear_predicted_forExport[[db_site]]


  # Part 6. Export plots for individual site-years---------------------------------------------
  yrange <- range(lst_bySiteYear_smoothed_All[[db_site]]$.fitted)
  ypad <- 0.1*diff(yrange)

  ylims <- c(yrange[1]-ypad, yrange[2]+ypad)
  xlims <- range(lst_bySiteYear_smoothed_All[[db_site]]$DoY_actual)


  spring_fit_bySite <- lst_bySiteYear_smoothed_spring[[db_site]] %>%
    left_join(lst_bySiteYear_CritDates_All[[db_site]], by = c("db_site", "process_year", "DoY_actual", "date"))

  fall_fit_bySite <- lst_bySiteYear_smoothed_fall[[db_site]] %>%
    left_join(lst_bySiteYear_CritDates_All[[db_site]], by = c("db_site", "process_year", "DoY_actual", "date"))

  plot_IndivYears_base <- lst_bySiteYear_fitted_All[[db_site]] %>%
    ggplot() +
    labs(x="DoY",
         y = expression(paste("T"[soil]," coeff. of var."))) +
    theme_pheno()


  plot_IndivYears_base_wCritDates <- plot_IndivYears_base +
    geom_point(aes(x=DoY_actual, y=Tsoil_CV, group=factor(process_year)), size =1, alpha = 0.2) +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_segment(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_segment(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) } +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_point(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = c("ECS", "SNS")), group=factor(process_year)), shape=21, color="white", size=3) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_point(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = c("ECS", "SNS")), group=factor(process_year)), shape=21, color="white", size=3) } +
    scale_color_manual(name = NULL,values = method_colors) +
    scale_fill_manual(name = NULL,values = method_colors) +
    theme(legend.position=c(.15,0.6)) +
    coord_cartesian(y=ylims, x=xlims)


  plot_IndivYears_base_wFitLines <- plot_IndivYears_base +
    {if(nrow(spring_fit_bySite) > 0) geom_line(data= spring_fit_bySite, mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, alpha = 0.6, color=fitted_spring_line_color) } +
    {if(nrow(fall_fit_bySite) > 0) geom_line(data= fall_fit_bySite, mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, alpha = 0.6, color=fitted_fall_line_color) } +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_segment(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_segment(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) } +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_point(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = c("ECS", "SNS")), group=factor(process_year)), shape=21, color="white", size=3) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_point(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = c("ECS", "SNS")), group=factor(process_year)), shape=21, color="white", size=3) } +
    scale_color_manual(name = NULL,values = method_colors) +
    scale_fill_manual(name = NULL,values = method_colors) +
    coord_cartesian(y=ylims, x=xlims)


  plot_IndivYears_base_forFacets <- plot_IndivYears_base +
    geom_point(aes(x=DoY_actual, y=Tsoil_CV, group=factor(process_year)), size =1, alpha = 0.2) +
    {if(nrow(spring_fit_bySite) > 0) geom_line(data= spring_fit_bySite, mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, alpha = 0.6, color=fitted_spring_line_color) } +
    {if(nrow(fall_fit_bySite) > 0) geom_line(data= fall_fit_bySite, mapping=aes(x=DoY_actual, y=.fitted, group=factor(process_year)), size=0.5, alpha = 0.6, color=fitted_fall_line_color) } +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_segment(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_segment(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual, xend=DoY_actual,y=-2, yend=.fitted, color=factor(lab)), show.legend = F) } +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_segment(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=DoY_actual, xend= ((DoY_actual-xlims[1])/2)+xlims[1],y=.fitted, yend=.fitted+(ylims[2]/3), color=factor(lab)), show.legend = F) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_segment(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual, xend=DoY_actual+((xlims[2]-DoY_actual)/2),y=.fitted, yend=.fitted+(ylims[2]/3), color=factor(lab)), show.legend = F) } +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_text(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=((DoY_actual-xlims[1])/2)+xlims[1], y=.fitted+(ylims[2]/3), label=DoY_actual, color=factor(lab),group=factor(process_year)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_text(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual+((xlims[2]-DoY_actual)/2), y=.fitted+(ylims[2]/3), label=DoY_actual, color=factor(lab),group=factor(process_year)), vjust =-0.5, hjust=0.5, fontface="bold", show.legend = F) } +
    {if(nrow(spring_fit_bySite %>% filter(lab %in% "ECS")) > 0) geom_point(data= spring_fit_bySite %>% filter(lab %in% "ECS"), mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = c("ECS", "SNS")), group=factor(process_year)), shape=21, color="white", size=3) } +
    {if(nrow(fall_fit_bySite %>% filter(lab %in% "SNS")) > 0) geom_point(data=fall_fit_bySite %>% filter(lab %in% "SNS"), mapping=aes(x=DoY_actual, y=.fitted, fill=factor(lab, levels = c("ECS", "SNS")), group=factor(process_year)), shape=21, color="white", size=3) } +
    scale_color_manual(name = NULL,values = method_colors) +
    scale_fill_manual(name = NULL,values = method_colors) +
    theme(legend.position = "bottom",
          legend.title = element_blank()) +
    guides(fill = guide_legend(nrow = 1),
           color = guide_legend(nrow = 1)) +
    coord_cartesian(y=ylims, x=xlims)



  m <- 1
  # Loop through each year
  for (m in seq_along(unique(lst_bySiteYear_fitted_All[[db_site]]$process_year))) {
    current_year <- unique(lst_bySiteYear_fitted_All[[db_site]]$process_year)[m]

    plot_facet_m <- plot_IndivYears_base_forFacets +
      ggforce::facet_wrap_paginate(. ~ process_year, ncol = 1, nrow = 1, page = m)

    plot_facet_m <- wrap_elements(plot_facet_m) #+ ggSiteTitle2(site.info) + theme_pheno()

    MAIN_LIST$plots$ALLCritDates[[as.character(current_year)]] <- plot_facet_m
  }



  # Set number of columns and rows for your facetted plot
  nrow <- 2
  ncol <- 2

  no_dat_years <- length(unique(lst_bySiteYear_fitted_All[[db_site]]$process_year))
  no_facets <- nrow * ncol
  no_pages <- ceiling(no_dat_years/no_facets)

  Plots_byYear_facets <- list()


  m <- 1
  for (m in 1:no_pages) {

    plot_facet_m <- plot_IndivYears_base_forFacets +
      ggforce::facet_wrap_paginate(. ~ process_year, ncol = ncol, nrow = nrow, page = m)

    plot_facet_m <- wrap_elements(plot_facet_m) #+ ggSiteTitle2(site.info) + theme_pheno()

    Plots_byYear_facets[[m]] <- plot_facet_m

  }

  # store plots in a list
  MAIN_LIST$plots$CritDates <- Plots_byYear_facets

  class(Plots_byYear_facets) <- c("arrangelist", class(Plots_byYear_facets))
  rm(m)



  if (!is.null(plot_export_path)) {
    message('')
    message('    ', 'Exporting ', "Tsoil CV", ' plot (2/2): ')
    pdf(paste0(plot_export_path, "TsoilCV_method/2_Tsoil CV transition dates_faceted_byYear", "/", sprintf("%s_%s_%s", db, site, paste0("TsoilCV transition dates_faceted_byYear.pdf"))),
        width = 12, height = 9)
    invisible(lapply(Plots_byYear_facets, print))
    dev.off()
  }




  message('\nEnding TsoilCV_Wrapped...\n')

  return(MAIN_LIST)

} # end TsoilCV_Wrapped



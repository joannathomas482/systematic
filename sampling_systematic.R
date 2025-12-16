library(shiny)
library(dplyr)

# Sample population creation
set.seed(123)
population <- data.frame(
  unit_id = 1:120,
  subgroup = rep(LETTERS[1:4], each = 30),   # 4 subgroups
  value = rnorm(120, mean = 50, sd = 8)
)

# UI
ui <- fluidPage(
  titlePanel("Stratified/Subgroup Sampling - Population Mean"),
  
  sidebarLayout(
    sidebarPanel(
      sliderInput("margin_error", "Margin of Error (d):",
                  min = 1, max = 10, value = 2, step = 0.5),
      numericInput("conf_level", "Confidence Level (%):", 95, min = 80, max = 99),
      numericInput("C0", "Fixed Cost (C0):", 400),
      numericInput("C1", "Cost per Subgroup (C1):", 150),
      numericInput("C2", "Cost per Unit (C2):", 12),
      numericInput("T1", "Time per Subgroup (hours):", 1.5),
      numericInput("T2", "Time per Unit (hours):", 0.25),
      actionButton("run_btn", "Run Analysis")
    ),
    
    mainPanel(
      verbatimTextOutput("results"),
      plotOutput("designPlot")
    )
  )
)

# Server
server <- function(input, output) {
  
  observeEvent(input$run_btn, {
    
    N <- nrow(population)
    true_mean <- mean(population$value)
    
    # Subgroup sizes and variances
    strata_info <- population %>%
      group_by(subgroup) %>%
      summarise(
        Nh = n(),
        Sh2 = var(value)
      )
    
    # Compute z-value from confidence level
    alpha <- 1 - input$conf_level / 100
    z <- qnorm(1 - alpha / 2)
    
    # Required sample size (Neyman allocation)
    numerator <- sum(strata_info$Nh * sqrt(strata_info$Sh2))
    n_required <- ceiling((z^2 * numerator^2) / (N^2 * input$margin_error^2))
    
    # Allocate sample to subgroups (cap at Nh)
    strata_info <- strata_info %>%
      mutate(
        nh = pmin(round(n_required * (Nh * sqrt(Sh2)) / numerator), Nh)
      )
    
    # Draw stratified sample safely
    sample_data <- population %>%
      group_by(subgroup) %>%
      group_modify(~ {
        nh <- strata_info$nh[strata_info$subgroup == .y$subgroup]
        sample_n(.x, size = nh)
      }) %>%
      ungroup()
    
    # Stratified mean estimator
    strata_means <- sample_data %>%
      group_by(subgroup) %>%
      summarise(mean_h = mean(value))
    
    estimate_mean <- sum(
      (strata_info$Nh / N) *
        strata_means$mean_h[match(strata_info$subgroup, strata_means$subgroup)]
    )
    
    # Bias
    bias <- estimate_mean - true_mean
    
    # Cost
    total_cost <- input$C0 + nrow(strata_info) * input$C1 + sum(strata_info$nh) * input$C2
    
    # Time
    total_time <- nrow(strata_info) * input$T1 + sum(strata_info$nh) * input$T2
    
    # Output results
    output$results <- renderPrint({
      cat("True Population Mean:", round(true_mean, 2), "\n")
      cat("Estimated Mean:", round(estimate_mean, 2), "\n")
      cat("Sampling Bias:", round(bias, 4), "\n")
      cat("Required Sample Size:", n_required, "\n")
      cat("Expected Cost:", total_cost, "\n")
      cat("Expected Time (hours):", total_time, "\n\n")
      print(strata_info)
    })
    
    # Design plot
    output$designPlot <- renderPlot({
      plot(1:nrow(strata_info), strata_info$nh, type = "b", pch = 19,
           xlab = "Subgroup", ylab = "Sample Size",
           xaxt = "n", main = "Stratified Sampling Design")
      axis(1, at = 1:nrow(strata_info), labels = strata_info$subgroup)
    })
    
  })
}

# Run app
shinyApp(ui = ui, server = server)

###############################################################################
# app.R — PMOP Diagnostic Nomogram Shiny Web Application
###############################################################################
# Deploy: shiny::runApp("app.R")
# Or publish to shinyapps.io
###############################################################################

library(shiny)
library(shinythemes)
library(shinycssloaders)
library(DT)
library(ggplot2)

# ============================================================================
# Model coefficients (shrunken, from bootstrapping)
# Replace with final coefficients from 02_lasso_and_model.R output
# ============================================================================
model_coefs <- list(
  intercept = -8.524,
  genes = c(
    CD44    =  0.342,
    FDFT1   = -0.251,
    SLC29A1 =  0.189,
    P2RY2   = -0.315,
    RHOBTB3 =  0.276,
    TNNC1   = -0.198,
    RPS6KA2 =  0.233,
    TSKU    = -0.287,
    CYP26B1 =  0.310,
    SEMA3B  = -0.224,
    SYT12   =  0.195,
    IL17RB  = -0.269,
    ELF3    =  0.301
  ),
  clinical = c(
    age    = 0.045,
    bmi    = -0.052,
    smoke  = 0.381
  )
)

gene_names <- c(
  "CD44"    = "CD44 Molecule",
  "FDFT1"   = "Farnesyl-Diphosphate Farnesyltransferase 1",
  "SLC29A1" = "Solute Carrier Family 29 Member 1",
  "P2RY2"   = "Purinergic Receptor P2Y2",
  "RHOBTB3" = "Rho-Related BTB Domain Containing 3",
  "TNNC1"   = "Troponin C1, Slow Skeletal and Cardiac Type",
  "RPS6KA2" = "Ribosomal Protein S6 Kinase A2",
  "TSKU"    = "Tsukushi, Small Leucine Rich Proteoglycan",
  "CYP26B1" = "Cytochrome P450 Family 26 Subfamily B Member 1",
  "SEMA3B"  = "Semaphorin 3B",
  "SYT12"   = "Synaptotagmin 12",
  "IL17RB"  = "Interleukin 17 Receptor B",
  "ELF3"    = "E74 Like ETS Transcription Factor 3"
)

# ============================================================================
# Risk score calculation
# ============================================================================
calculate_risk <- function(gene_expressions, age, bmi, smoke) {
  risk <- model_coefs$intercept
  
  for (gene in names(model_coefs$genes)) {
    risk <- risk + model_coefs$genes[gene] * gene_expressions[gene]
  }
  
  risk <- risk + model_coefs$clinical["age"]   * age
  risk <- risk + model_coefs$clinical["bmi"]   * bmi
  risk <- risk + model_coefs$clinical["smoke"] * smoke
  
  return(risk)
}

calculate_probability <- function(risk_score) {
  return(1 / (1 + exp(-risk_score)))
}

get_risk_category <- function(prob) {
  if (prob < 0.2) return(list(cat = "Low Risk", color = "#2ECC40"))
  if (prob < 0.5) return(list(cat = "Moderate Risk", color = "#FFDC00"))
  if (prob < 0.8) return(list(cat = "High Risk", color = "#FF851B"))
  return(list(cat = "Very High Risk", color = "#FF4136"))
}

# ============================================================================
# UI
# ============================================================================
ui <- fluidPage(
  theme = shinytheme("flatly"),
  
  tags$head(
    tags$style(HTML("
      .main-header { 
        background: linear-gradient(135deg, #2C3E50, #3498DB);
        color: white; padding: 20px; border-radius: 8px; margin-bottom: 20px;
        text-align: center;
      }
      .result-box {
        background: #f8f9fa; border-radius: 12px; padding: 20px;
        border: 2px solid #dee2e6; margin-top: 15px;
      }
      .risk-badge {
        font-size: 28px; font-weight: bold; padding: 10px 20px;
        border-radius: 8px; display: inline-block;
      }
      .form-group { margin-bottom: 8px; }
      .gene-input { 
        background: #fefefe; border: 1px solid #ddd; border-radius: 4px;
        padding: 2px 8px;
      }
    "))
  ),
  
  # Header
  div(class = "main-header",
    h2("PMOP Diagnostic Nomogram"),
    p("Postmenopausal Osteoporosis Risk Assessment Tool",
      style = "font-size: 16px; opacity: 0.9;"),
    p("Department of Orthopedics, the Fourth Affiliated Hospital, 
       Zhejiang University School of Medicine",
      style = "font-size: 12px; opacity: 0.7;")
  ),
  
  # Main layout
  sidebarLayout(
    sidebarPanel(
      width = 5,
      
      h4("Clinical Variables", style = "color: #2C3E50; border-bottom: 2px solid #3498DB; padding-bottom: 5px;"),
      
      fluidRow(
        column(6,
          numericInput("age", "Age (years)", 
            value = 65, min = 50, max = 90, step = 1),
          numericInput("bmi", "BMI (kg/m\u00B2)", 
            value = 24, min = 15, max = 45, step = 0.1)
        ),
        column(6,
          selectInput("smoke", "Smoking Status",
            choices = c("Never" = 0, "Ever/Current" = 1),
            selected = 0),
          br(),
          actionButton("calculate", "Calculate Risk",
            icon = icon("calculator"),
            style = "color: white; background-color: #3498DB; 
                     border: none; padding: 10px 20px; font-size: 16px;
                     width: 100%; margin-top: 10px;")
        )
      ),
      
      hr(),
      
      h4(HTML("Gene Expression (log<sub>2</sub> normalized)"), 
         style = "color: #2C3E50; border-bottom: 2px solid #E74C3C; padding-bottom: 5px;"),
      
      p("Enter log2-transformed and z-score standardized expression values.",
        style = "font-size: 12px; color: #888;"),
      
      fluidRow(
        column(4,
          div(class = "gene-input",
            numericInput("CD44",    "CD44",    value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("FDFT1",   "FDFT1",   value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("SLC29A1", "SLC29A1", value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("P2RY2",   "P2RY2",   value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("RHOBTB3", "RHOBTB3", value = 0, step = 0.1))
        ),
        column(4,
          div(class = "gene-input",
            numericInput("TNNC1",   "TNNC1",   value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("RPS6KA2", "RPS6KA2", value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("TSKU",    "TSKU",    value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("CYP26B1", "CYP26B1", value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("SEMA3B",  "SEMA3B",  value = 0, step = 0.1))
        ),
        column(4,
          div(class = "gene-input",
            numericInput("SYT12",   "SYT12",   value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("IL17RB",  "IL17RB",  value = 0, step = 0.1)),
          div(class = "gene-input",
            numericInput("ELF3",    "ELF3",    value = 0, step = 0.1))
        )
      ),
      
      br(),
      p("Note: Expression values should be batch-corrected and standardized 
         using training dataset mean/SD.",
        style = "font-size: 11px; color: #aaa; font-style: italic;")
    ),
    
    # Results panel
    mainPanel(
      width = 7,
      
      # Risk result
      uiOutput("risk_result") %>% withSpinner(color = "#3498DB"),
      
      br(),
      
      # Details tabs
      tabsetPanel(
        type = "tabs",
        
        tabPanel("Risk Breakdown",
          br(),
          plotOutput("waterfall_plot", height = "350px") %>% 
            withSpinner(color = "#3498DB"),
          p("Contribution of each predictor to the total risk score. 
             Positive bars indicate increased risk; negative bars indicate decreased risk.",
            style = "font-size: 12px; color: #888; margin-top: 5px;")
        ),
        
        tabPanel("Model Coefficients",
          br(),
          DTOutput("coef_table")
        ),
        
        tabPanel("About",
          br(),
          div(class = "result-box",
            h4("Study Information"),
            p("This nomogram was developed using transcriptomic data 
               (13 estrogen-response pathway genes) combined with clinical 
               variables (age, BMI, smoking status) from:"),
            tags$ul(
              tags$li("Training cohort: GSE152073 (n = 90, Affymetrix microarray)"),
              tags$li("Validation cohort: Institutional data (n = 18, Illumina RNA-seq)")
            ),
            p("The model was built using LASSO regression with 10-fold 
               cross-validation and internally validated with 1,000 bootstrap 
               iterations. Cross-platform harmonization was performed using 
               gene-wise z-score standardization and ComBat batch correction."),
            br(),
            h4("Citation"),
            p("Huang LY, Chen Y, Song LR, et al. Construction and validation 
               of a nomogram for the diagnosis of postmenopausal osteoporosis. 
               Int J Mol Med. 2026."),
            br(),
            h4("Disclaimer"),
            p("This tool is for research purposes only and should not be used 
               as the sole basis for clinical decision-making. The nomogram 
               requires prospective validation in larger, multi-center cohorts 
               before clinical application.", 
              style = "color: #E74C3C; font-style: italic;")
          )
        )
      )
    )
  )
)

# ============================================================================
# Server
# ============================================================================
server <- function(input, output, session) {
  
  # Calculate risk on button click
  risk_data <- eventReactive(input$calculate, {
    gene_exp <- c(
      CD44    = input$CD44,
      FDFT1   = input$FDFT1,
      SLC29A1 = input$SLC29A1,
      P2RY2   = input$P2RY2,
      RHOBTB3 = input$RHOBTB3,
      TNNC1   = input$TNNC1,
      RPS6KA2 = input$RPS6KA2,
      TSKU    = input$TSKU,
      CYP26B1 = input$CYP26B1,
      SEMA3B  = input$SEMA3B,
      SYT12   = input$SYT12,
      IL17RB  = input$IL17RB,
      ELF3    = input$ELF3
    )
    
    risk <- calculate_risk(gene_exp, input$age, input$bmi, 
                           as.numeric(input$smoke))
    prob <- calculate_probability(risk)
    cat  <- get_risk_category(prob)
    
    # Individual contributions
    gene_contrib <- sapply(names(model_coefs$genes), function(g) {
      model_coefs$genes[g] * gene_exp[g]
    })
    clin_contrib <- c(
      Age      = model_coefs$clinical["age"]   * input$age,
      BMI      = model_coefs$clinical["bmi"]   * input$bmi,
      Smoking  = model_coefs$clinical["smoke"] * as.numeric(input$smoke)
    )
    
    all_contrib <- c(gene_contrib, clin_contrib)
    
    return(list(
      risk_score = risk,
      probability = prob,
      category = cat,
      contributions = all_contrib
    ))
  })
  
  # Risk result display
  output$risk_result <- renderUI({
    req(risk_data())
    rd <- risk_data()
    
    div(class = "result-box",
      fluidRow(
        column(6,
          h4("Predicted Probability of PMOP", 
             style = "color: #2C3E50;"),
          h1(paste0(round(rd$probability * 100, 1), "%"),
             style = paste0("font-size: 48px; color: ", rd$category$color, 
                           "; font-weight: bold;")),
          span(class = "risk-badge",
               style = paste0("background-color: ", rd$category$color, 
                             "; color: white; font-size: 18px;"),
               rd$category$cat)
        ),
        column(6,
          h4("Risk Score", style = "color: #2C3E50;"),
          h3(paste0(round(rd$risk_score, 3)), 
             style = "color: #555;"),
          br(),
          p("The risk score is the linear predictor from the logistic 
             regression model. A higher score indicates greater likelihood 
             of PMOP.",
            style = "font-size: 12px; color: #888;"),
          p(paste0("Threshold for high-risk classification: ", 
                   round(log(0.5/(1-0.5)), 3)),
            style = "font-size: 12px; color: #888;")
        )
      ),
      
      # Progress bar visualization
      div(style = "margin-top: 20px;",
        div(style = "display: flex; justify-content: space-between; 
                     font-size: 11px; color: #888;",
          span("0%"), span("Low"), span("Moderate"), 
          span("High"), span("Very High"), span("100%")
        ),
        div(style = paste0(
          "height: 12px; background: linear-gradient(to right, ",
          "#2ECC40 0%, #2ECC40 20%, ", 
          "#FFDC00 20%, #FFDC00 50%, ",
          "#FF851B 50%, #FF851B 80%, ",
          "#FF4136 80%, #FF4136 100%); ",
          "border-radius: 6px; position: relative; margin: 5px 0;"
        ),
          div(style = paste0(
            "position: absolute; top: -3px; left: ", 
            min(rd$probability * 100, 98), "%; ",
            "width: 8px; height: 18px; background: #2C3E50; ",
            "border-radius: 4px; transition: left 0.5s ease;"
          ))
        )
      )
    )
  })
  
  # Waterfall plot
  output$waterfall_plot <- renderPlot({
    req(risk_data())
    rd <- risk_data()
    
    contrib_df <- data.frame(
      Predictor = names(rd$contributions),
      Contribution = rd$contributions,
      Type = ifelse(names(rd$contributions) %in% 
                      c("Age", "BMI", "Smoking"), 
                    "Clinical", "Gene"),
      stringsAsFactors = FALSE
    )
    
    contrib_df <- contrib_df[order(contrib_df$Contribution, decreasing = TRUE), ]
    contrib_df$Predictor <- factor(contrib_df$Predictor, 
                                    levels = contrib_df$Predictor)
    
    ggplot(contrib_df, aes(x = Predictor, y = Contribution, fill = Type)) +
      geom_bar(stat = "identity", width = 0.7) +
      geom_hline(yintercept = 0, linewidth = 0.8) +
      scale_fill_manual(values = c("Gene" = "#E74C3C", "Clinical" = "#3498DB")) +
      coord_flip() +
      labs(x = "", y = "Contribution to Risk Score",
           title = "Predictor Contributions to Risk Score") +
      theme_minimal(base_size = 13) +
      theme(
        legend.position = "bottom",
        plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
        panel.grid.major.y = element_blank()
      )
  })
  
  # Coefficient table
  output$coef_table <- renderDT({
    all_names <- c(names(model_coefs$genes), "age", "bmi", "smoke")
    all_coefs <- c(model_coefs$genes, model_coefs$clinical)
    
    df <- data.frame(
      Predictor = all_names,
      Coefficient = round(all_coefs, 4),
      `Odds Ratio` = round(exp(all_coefs), 4),
      Interpretation = ifelse(all_coefs > 0, 
        "Risk factor (+)",
        "Protective factor (-)"),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    
    # Add descriptions
    desc_lookup <- c(gene_names,
      "age" = "Age (years)",
      "bmi" = "Body Mass Index",
      "smoke" = "Smoking Status"
    )
    df$Description <- desc_lookup[all_names]
    
    datatable(df, 
      options = list(pageLength = 18, dom = 't', ordering = FALSE),
      rownames = FALSE,
      caption = "Model coefficients after shrinkage. Intercept = -8.524"
    ) %>%
      formatStyle("Interpretation",
        backgroundColor = styleEqual(
          c("Risk factor (+)", "Protective factor (-)"), 
          c("#FFE5E5", "#E5F5E5")
        )
      )
  })
}

# ============================================================================
# Run app
# ============================================================================
shinyApp(ui = ui, server = server)

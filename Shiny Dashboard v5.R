

packages <- c(
  "shinydashboard",
  "shiny",
  "bslib",
  "readxl",
  "dplyr",
  "ggplot2",
  "rlang",
  "tidyr",
  "ComplexUpset",
  "ggrepel"
)

for (pkg in packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}


options(shiny.maxRequestSize = 100 * 1024^2) #Increases max size of files we import

###############
# FUNCTION LIST
###############

# Import Excel data
DataImp <- function(File_path, sheet_name, row_skip) {
  
  read_excel(
    File_path,
    sheet = sheet_name,
    skip = row_skip
  )
}


# Clean selected data
cleanData <- function(.data, selected_columns, identifier_column) {
  
  columns_to_keep <- unique(c(
    identifier_column,
    selected_columns
  ))
  
  selectdata <- dplyr::select(
    .data,
    dplyr::all_of(columns_to_keep)
  )
  
  trans_dataset <- dplyr::mutate(
    selectdata,
    dplyr::across(
      dplyr::all_of(selected_columns),
      ~ suppressWarnings(as.numeric(as.character(.x)))
    )
  )
  
  clean_dataset <- dplyr::mutate(
    trans_dataset,
    dplyr::across(
      dplyr::all_of(selected_columns),
      ~ tidyr::replace_na(.x, 1)
    )
  )
  
  clean_dataset
}

#Function for volcano plots
Volcano <- function(
    data,
    p_col,
    fc_col,
    identifier_column,
    title = NULL,
    p_threshold = 0.05,
    fc_threshold = 1,
    n_labels = 10
) {
  
  required_cols <- c(
    identifier_column,
    p_col,
    fc_col
  )
  
  missing_cols <- setdiff(
    required_cols,
    colnames(data)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      "Column(s) not found: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  if (identical(p_col, fc_col)) {
    stop("Select different columns for p-value and fold change.")
  }
  
  VolPB <- data.frame(
    Gene_ID = data[[identifier_column]],
    P_Value = suppressWarnings(
      as.numeric(as.character(data[[p_col]]))
    ),
    Fold_Change = suppressWarnings(
      as.numeric(as.character(data[[fc_col]]))
    )
  )
  
  VolPB <- VolPB[
    !is.na(VolPB$P_Value) &
      !is.na(VolPB$Fold_Change) &
      is.finite(VolPB$P_Value) &
      is.finite(VolPB$Fold_Change) &
      VolPB$P_Value > 0 &
      VolPB$P_Value <= 1 &
      VolPB$Fold_Change > 0,
  ]
  
  validate(
    need(
      nrow(VolPB) > 0,
      "No valid rows are available for this comparison."
    )
  )
  
  VolPB$Log2_FC <- log2(VolPB$Fold_Change)
  VolPB$Log_P <- -log10(VolPB$P_Value)
  
  VolPB$Significance <- ifelse(
    VolPB$P_Value < p_threshold &
      abs(VolPB$Log2_FC) >= fc_threshold,
    "Significant",
    "Not Significant"
  )
  
  LabelData <- VolPB[
    VolPB$Significance == "Significant",
  ]
  
  LabelData <- LabelData[order(LabelData$P_Value), ]
  LabelData <- head(LabelData, n_labels)
  
  ggplot(
    VolPB,
    aes(x = Log2_FC, y = Log_P)
  ) +
    geom_point(
      data = subset(
        VolPB,
        Significance == "Not Significant"
      ),
      color = "grey50",
      alpha = 0.25,
      size = 1.5
    ) +
    geom_point(
      data = subset(
        VolPB,
        Significance == "Significant"
      ),
      color = "red",
      alpha = 0.8,
      size = 2
    ) +
    geom_hline(
      yintercept = -log10(p_threshold),
      linetype = "dashed",
      color = "grey40"
    ) +
    geom_vline(
      xintercept = c(-fc_threshold, fc_threshold),
      linetype = "dashed",
      color = "grey40"
    ) +
    geom_text_repel(
      data = LabelData,
      aes(label = Gene_ID),
      size = 5,
      color = "black",
      box.padding = 0.6,
      point.padding = 0.3,
      min.segment.length = 0,
      max.overlaps = Inf
    ) +
    labs(
      title = title,
      x = "log2 Fold Change",
      y = "-log10(P-value)"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 10)
    )
}
#Function for top10 data graph
top10data <- function(
    data,
    var,
    identifier_column,
    direction = "Upregulated",
    n = 10
) {
  
  # Check required columns
  required_cols <- c(
    identifier_column,
    var
  )
  
  missing_cols <- setdiff(
    required_cols,
    colnames(data)
  )
  
  validate(
    need(
      length(missing_cols) == 0,
      paste(
        "Column(s) not found:",
        paste(missing_cols, collapse = ", ")
      )
    )
  )
  
  validate(
    need(
      var != identifier_column,
      "The identifier column cannot be used as a fold-change column."
    ),
    need(
      direction %in% c("Upregulated", "Downregulated"),
      "Please select a valid regulation direction."
    )
  )
  
  plot_data <- data.frame(
    Identifier = as.character(data[[identifier_column]]),
    Fold_Change = suppressWarnings(
      as.numeric(as.character(data[[var]]))
    )
  )
  
  plot_data <- plot_data %>%
    filter(
      !is.na(Identifier),
      trimws(Identifier) != "",
      !is.na(Fold_Change),
      is.finite(Fold_Change),
      Fold_Change > 0
    )

  
  if (direction == "Upregulated") {
    
    plot_data <- plot_data %>%
      filter(Fold_Change > 1) %>%
      arrange(desc(Fold_Change))
    
  } else {
    
    plot_data <- plot_data %>%
      filter(Fold_Change < 1) %>%
      arrange(Fold_Change)
    
  }
  
  # Select the top N observations
  top_data <- plot_data %>%
    slice_head(n = n)
  
  validate(
    need(
      nrow(top_data) > 0,
      paste0(
        "No ",
        tolower(direction),
        " miRNAs were found in column '",
        var,
        "'. Check that your fold-change values are ratios and ",
        "that values fall on the expected side of 1."
      )
    )
  )
  
  # Preserve the requested bar order
  top_data$Identifier <- factor(
    top_data$Identifier,
    levels = rev(unique(top_data$Identifier))
  )
  
  # Plot Top N
  ggplot(
    top_data,
    aes(
      x = Identifier,
      y = Fold_Change
    )
  ) +
    geom_col(
      fill = "steelblue",
      width = 0.75
    ) +
    coord_flip() +
    labs(
      title = paste(
        "Top",
        n,
        direction,
        "MiRNAs by",
        var
      ),
      x = "MiRNA",
      y = "Fold Change"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    )
}


#####################
# UPSET PLOT FUNCTION
#####################

upsetplot <- function(
    data,
    identifier_column,
    selected_columns,
    fc_threshold = 2
) {
  
  required_cols <- c(
    identifier_column,
    selected_columns
  )
  
  missing_cols <- setdiff(
    required_cols,
    colnames(data)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      "Column(s) not found: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  validate(
    need(
      length(selected_columns) >= 2,
      "Please select at least two analysis columns."
    ),
    need(
      !identifier_column %in% selected_columns,
      "The identifier column cannot be an analysis column."
    )
  )
  
  upset_data <- data %>%
    mutate(
      across(
        all_of(selected_columns),
        ~ suppressWarnings(as.numeric(as.character(.x)))
      )
    )
  
  selected_sets <- lapply(
    selected_columns,
    function(col) {
      upset_data[[identifier_column]][
        !is.na(upset_data[[col]]) &
          upset_data[[col]] > fc_threshold
      ]
    }
  )
  
  selected_sets <- lapply(
    selected_sets,
    function(x) {
      unique(x[!is.na(x) & x != ""])
    }
  )
  
  all_ids <- unique(
    unlist(selected_sets, use.names = FALSE)
  )
  
  validate(
    need(
      length(all_ids) > 0,
      paste0(
        "No identifiers meet the fold-change threshold of > ",
        fc_threshold,
        "."
      )
    )
  )
  
  set_names <- paste0(
    "Set_",
    seq_along(selected_columns)
  )
  
  upset_df <- data.frame(
    Identifier = all_ids,
    lapply(
      selected_sets,
      function(x) all_ids %in% x
    ),
    check.names = FALSE
  )
  
  names(upset_df) <- c(
    "Identifier",
    set_names
  )
  
  names(set_names) <- selected_columns
  
  ComplexUpset::upset(
    upset_df,
    intersect = set_names,
    base_annotations = list(
      "Intersection size" =
        ComplexUpset::intersection_size(
          counts = FALSE,
          fill = "steelblue"
        ) +
        geom_text(
          aes(label = Identifier),
          position = position_stack(vjust = 0.8),
          size = ,
          check_overlap = TRUE
        )
    ),
    set_sizes = ComplexUpset::upset_set_size(
      geom = geom_bar(fill = "steelblue")
    )
  )
}


#########
# SHINY UI
##########

ui <- dashboardPage(
  
  dashboardHeader(
    title = "Easy Analysis"
  ),
  
  dashboardSidebar(
    #Declares titles and assigns variable names for different pages
    sidebarMenu(
      
      menuItem(
        "Home",
        tabName = "Home",
        icon = icon("dashboard")
      ),
      
      menuItem(
        "RNA Volcano Plot",
        tabName = "miRNA",
        icon = icon("chart-scatter")
      ),
      
      menuItem(
        "Upregulated/Downregulated",
        tabName = "Top10",
        icon = icon("chart-bar")
      ),
      
      menuItem(
        "RNA Upset Plotting",
        tabName = "Upset",
        icon = icon("th")
      )
    )
  ),
  
  dashboardBody(
    #Declares content for each page (Home, Top10, etc.)
    tabItems(
      tabItem(
        tabName = "Home",
        
        fluidRow(
          
          box(
            title = "Data Import",
            width = 4,
            
            fileInput(
              inputId = "File_path",
              label = "Upload Excel File",
              accept = c(".xlsx", ".xls")
            )
          ),
          
          box(
            width = 4,
            uiOutput("sheet_selector")
          ),
          
          box(
            width = 4,
            uiOutput("skip_selector")
          )
        ),
        
        fluidRow(
          box(
            width = 12,
            title = "Select Identifier Column",
            status = "primary",
            solidHeader = TRUE,
            uiOutput("identifier_selector")
          )
        ),
        
        fluidRow(
          box(
            width = 12,
            title = "Select Columns to Analyse",
            uiOutput("selection_panel")
          )
        )
      ),
      
      
      tabItem(
        tabName = "miRNA",
        
        box(
          width = 12,
          uiOutput("plot_selector")
        ),
        
        fluidRow(
          box(
            width = 12,
            plotOutput(
              outputId = "scatterplot",
              height = "600px"
            )
          )
        )
      ),
      
      
      
      tabItem(
        tabName = "Top10",
        
        box(
          width = 12,
          title = "Upregulated / Downregulated miRNAs",
          status = "primary",
          solidHeader = TRUE,
          
          p(
            "Select a fold-change column and regulation direction ",
            "to identify the Top 10 miRNAs."
          ),
          
          uiOutput("top10_selector")
        ),
        
        fluidRow(
          box(
            width = 12,
            title = "Top 10 miRNAs",
            plotOutput(
              outputId = "top10_plot",
              height = "650px",
              width = "100%"
            )
          )
        )
      ),
      
      
      
      tabItem(
        tabName = "Upset",
        
        box(
          width = 12,
          title = "Micro RNA UpSet Plotting",
          
          plotOutput(
            outputId = "upset",
            height = "700px",
            width = "100%"
          )
        )
      )
    )
  )
)


##############
# SHINY SERVER
#Shiny server runs constantly, always checming for changes / updates to inputs
#Used here as another layer of validation, ensuring inputs are in correct format / not empty
server <- function(input, output, session) {
  
  selection_confirmed <- reactiveVal(FALSE)
  
  
#Sheet select
  
  workbook_sheets <- reactive({
    
    req(input$File_path)
    
    tryCatch(
      excel_sheets(input$File_path$datapath),
      
      error = function(e) {
        validate(
          need(
            FALSE,
            paste(
              "Unable to read Excel workbook:",
              e$message
            )
          )
        )
      }
    )
  })
  
  
#Sheet select
  
  output$sheet_selector <- renderUI({
    
    req(input$File_path)
    
    sheets <- workbook_sheets()
    
    validate(
      need(
        length(sheets) > 0,
        "No worksheets were found in this workbook."
      )
    )
    
    selectInput(
      inputId = "sheet_name",
      label = "Select worksheet containing your data:",
      choices = sheets,
      selected = sheets[1]
    )
  })
  
  
#Row skip select
  
  output$skip_selector <- renderUI({
    
    req(input$File_path, input$sheet_name)
    
    numericInput(
      inputId = "row_skip",
      label = "Rows to skip before column headers:",
      value = 18,
      min = 0,
      step = 1
    )
  })
  
  
#Dataset Import
  
  dataset <- reactive({
    
    req(
      input$File_path,
      input$sheet_name,
      input$row_skip
    )
    
    tryCatch(
      DataImp(
        File_path = input$File_path$datapath,
        sheet_name = input$sheet_name,
        row_skip = input$row_skip
      ),
      
      error = function(e) {
        validate(
          need(
            FALSE,
            paste(
              "Unable to read the Excel file:",
              e$message
            )
          )
        )
      }
    )
  })
  
  
#Reset on file change
  
  observeEvent(input$File_path, {
    
    selection_confirmed(FALSE)
    
    updateCheckboxGroupInput(
      session,
      "selected_columns",
      selected = character(0)
    )
  })
  
  
  observeEvent(
    list(input$sheet_name, input$row_skip),
    {
      selection_confirmed(FALSE)
    },
    ignoreInit = TRUE
  )
  
  
#ID column select
  
  output$identifier_selector <- renderUI({
    
    req(
      input$File_path,
      input$sheet_name,
      input$row_skip
    )
    
    data <- dataset()
    all_columns <- colnames(data)
    
    validate(
      need(
        length(all_columns) > 0,
        "No columns were found in the worksheet."
      )
    )
    
    default_identifier <- if (
      !is.null(input$identifier_column) &&
      input$identifier_column %in% all_columns
    ) {
      input$identifier_column
    } else {
      all_columns[1]
    }
    
    selectInput(
      inputId = "identifier_column",
      label = "Choose the column containing your identifiers:",
      choices = all_columns,
      selected = default_identifier,
      width = "100%"
    )
  })
  
  
  #Analysis Selection
  
  output$selection_panel <- renderUI({
    
    req(
      input$File_path,
      input$sheet_name,
      input$row_skip,
      input$identifier_column
    )
    
    data <- dataset()
    all_columns <- colnames(data)
    
    selectable_columns <- setdiff(
      all_columns,
      c("name", input$identifier_column)
    )
    
    if (!selection_confirmed()) {
      
      tagList(
        
        checkboxGroupInput(
          inputId = "selected_columns",
          label = "Select columns to analyse:",
          choices = selectable_columns,
          
          selected = intersect(
            if (is.null(input$selected_columns)) {
              character(0)
            } else {
              input$selected_columns
            },
            selectable_columns
          ),
          
          width = "100%"
        ),
        
        actionButton(
          inputId = "confirm_selection",
          label = "Confirm Selection",
          class = "btn-primary"
        )
      )
      
    } else {
      
      selected_text <- if (
        !is.null(input$selected_columns) &&
        length(input$selected_columns) > 0
      ) {
        paste(
          input$selected_columns,
          collapse = ", "
        )
      } else {
        "No columns selected"
      }
      
      tagList(
        
        tags$p(
          tags$strong("Identifier column: "),
          input$identifier_column
        ),
        
        tags$p(
          tags$strong("Selected analysis columns: "),
          selected_text
        ),
        
        actionButton(
          inputId = "change_selection",
          label = "Change Selection",
          class = "btn-secondary"
        )
      )
    }
  })
  
  
 #Reset ID
  
  observeEvent(
    input$identifier_column,
    {
      selection_confirmed(FALSE)
    },
    ignoreInit = TRUE
  )
  
  #Select Confirm
  
  observeEvent(input$confirm_selection, {
    
    req(input$identifier_column)
    
    validate(
      need(
        !is.null(input$selected_columns) &&
          length(input$selected_columns) > 0,
        "Please select at least one analysis column."
      ),
      
      need(
        !input$identifier_column %in% input$selected_columns,
        "The identifier column cannot also be an analysis column."
      )
    )
    
    selection_confirmed(TRUE)
  })
  
  
  observeEvent(input$change_selection, {
    selection_confirmed(FALSE)
  })

  
  clean_dataset <- reactive({
    
    req(
      selection_confirmed(),
      input$selected_columns,
      input$identifier_column
    )
    
    data <- dataset()
    
    required_columns <- c(
      input$identifier_column,
      input$selected_columns
    )
    
    missing_columns <- setdiff(
      required_columns,
      colnames(data)
    )
    
    validate(
      need(
        length(missing_columns) == 0,
        paste(
          "The following columns could not be found:",
          paste(missing_columns, collapse = ", ")
        )
      )
    )
    
    cleanData(
      .data = data,
      selected_columns = input$selected_columns,
      identifier_column = input$identifier_column
    )
  })
  
  
  output$plot_selector <- renderUI({
    
    req(
      selection_confirmed(),
      input$identifier_column
    )
    
    data <- clean_dataset()
    
    plot_columns <- setdiff(
      colnames(data),
      input$identifier_column
    )
    
    validate(
      need(
        length(plot_columns) >= 2,
        "At least two analysis columns are required for plotting."
      )
    )
    
    p_candidates <- plot_columns[
      grepl(
        "p.?value|p.?val|t-test p",
        plot_columns,
        ignore.case = TRUE
      )
    ]
    
    fc_candidates <- plot_columns[
      grepl(
        "fold.?change",
        plot_columns,
        ignore.case = TRUE
      )
    ]
    
    tagList(
      
      h4("Volcano Plot"),
      
      selectInput(
        inputId = "p_value_col",
        label = "Select P-value column:",
        choices = plot_columns,
        
        selected = if (length(p_candidates) > 0) {
          p_candidates[1]
        } else {
          plot_columns[1]
        }
      ),
      
      selectInput(
        inputId = "fold_change_col",
        label = "Select Fold Change column:",
        choices = plot_columns,
        
        selected = if (length(fc_candidates) > 0) {
          fc_candidates[1]
        } else {
          plot_columns[min(2, length(plot_columns))]
        }
      ),
      
      textInput(
        inputId = "volcano_title",
        label = "Plot title:",
        value = "Volcano Plot"
      )
    )
  })
  
  
  
  output$scatterplot <- renderPlot({
    
    req(
      selection_confirmed(),
      input$p_value_col,
      input$fold_change_col,
      input$identifier_column
    )
    
    data <- clean_dataset()
    
    validate(
      need(
        input$p_value_col %in% colnames(data),
        "Please select a valid P-value column."
      ),
      
      need(
        input$fold_change_col %in% colnames(data),
        "Please select a valid Fold Change column."
      ),
      
      need(
        input$p_value_col != input$fold_change_col,
        "Please select two different columns."
      )
    )
    
    Volcano(
      data = data,
      p_col = input$p_value_col,
      fc_col = input$fold_change_col,
      identifier_column = input$identifier_column,
      title = input$volcano_title
    )
  })
  
  

  
  # Controls for the Top 10 tab
  output$top10_selector <- renderUI({
    
    req(
      selection_confirmed(),
      input$identifier_column
    )
    
    data <- clean_dataset()
    
    plot_columns <- setdiff(
      colnames(data),
      input$identifier_column
    )
    
    validate(
      need(
        length(plot_columns) > 0,
        "No analysis columns are available for the Top 10 plot."
      )
    )
    
    fc_candidates <- plot_columns[
      grepl(
        "fold.?change",
        plot_columns,
        ignore.case = TRUE
      )
    ]
    
    default_column <- if (length(fc_candidates) > 0) {
      fc_candidates[1]
    } else {
      plot_columns[1]
    }
    
    tagList(
      
      selectInput(
        inputId = "top10_column",
        label = "Select fold-change column:",
        choices = plot_columns,
        selected = default_column,
        width = "100%"
      ),
      
      radioButtons(
        inputId = "top10_direction",
        label = "Select regulation direction:",
        choices = c(
          "Upregulated" = "Upregulated",
          "Downregulated" = "Downregulated"
        ),
        selected = "Upregulated",
        inline = TRUE
      )
    )
  })
  
  
  # Render the Top 10 plot
  output$top10_plot <- renderPlot({
    
    req(
      selection_confirmed(),
      input$top10_column,
      input$top10_direction,
      input$identifier_column
    )
    
    data <- clean_dataset()
    
    validate(
      need(
        input$top10_column %in% colnames(data),
        "Please select a valid fold-change column."
      )
    )
    
    top10data(
      data = data,
      var = input$top10_column,
      identifier_column = input$identifier_column,
      direction = input$top10_direction,
      n = 10
    )
  })
  
  
  output$upset <- renderPlot({
    
    req(
      selection_confirmed(),
      input$identifier_column,
      input$selected_columns
    )
    
    validate(
      need(
        length(input$selected_columns) >= 2,
        "Please select at least two analysis columns on the Home tab."
      )
    )
    
    upsetplot(
      data = clean_dataset(),
      identifier_column = input$identifier_column,
      selected_columns = input$selected_columns,
      fc_threshold = 2
    )
  })
  
}

#Final call for all aspects of the Shiny App
shinyApp(
  ui = ui,
  server = server
)

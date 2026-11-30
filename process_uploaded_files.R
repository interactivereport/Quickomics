output$upload.files.ui <- renderUI({
 tagList(tags$div(
  tags$p("Prepare your own data files in Excel, save them as csv files and upload here. The system will automatically process the files and create the R data files."),
  tags$p(
    tags$strong("Uploading tool supports complete sets of data files and comparison-only data file."),
    style = "color: blue;"
  ),
  tags$p(
    tags$strong("Upload complete data files: "),
    tags$span("You need sample metadata file, expression data file, and comparison data file.")
  ),
  tags$p(
    tags$strong("Upload comparison data file only: "),
    tags$span("You need a comparison data file that meets the comparison data file header requirement shown right above the comparison data file uploading box.")
  ),
  tags$p(
    tags$em("In both cases, the system can create gene/protein annotation based on the IDs from data files, or you can upload your own Gene/Protein Name file."),
    style = "color: blue;"
  )),
  tags$a(href="RNA_Seq_Demo.zip", "Download RNA-Seq example csv files (200 genes from mouse microglia dataset)"),
  tags$br(),
  tags$a(href="Proteomics_Demo.zip", "Download Proteomics example csv files (200 proteins from AD PD dataset)"),
  tags$hr(),
  textInput("F_project_name", label="Project Name", value=""),
  radioButtons("Fspecies",label="Select Species", choices=c("human","mouse", "rat"), inline = T, selected="human"),
  tags$hr(),
  tags$p("Sample MetaData must have sampleid and group columns, with additional columns optional. The sample names in sampleid column must match the expression data file."),
  fileInput("F_sample", "Sample MetaData File"),
  tags$hr(),
  tags$p("Expression data should be matrix of expression values with genes/proteins as rows, and samples as columns.  The unique IDs for genes/proteins are in the first column. We recommend using log of normalized expression values (e.g. log2(TPM+1). Upload csv file, can be compressed as .gz or .zip file."),
  fileInput("F_exp", "Expression Data File"),
  tags$hr(),
  tags$p(
    "Comparison data should have ", 
    tags$strong("five columns, UniqueID, test, Adj.P.Value, P.Value and logFC"), 
    ". The comparison names are listed in test column. Upload csv or txt file, can be compressed as .gz or .zip file."
  ),
  fileInput("F_comp", "Comparison Data File"),
  tags$hr(),
  checkboxInput("F_annot_auto", "Create Gene/Protein Name File automatically (or uncheck to upload your own file)", TRUE, width="90%"),
  #radioButtons("F_annot_auto", label="Create Gene/Protein Names automatically:", inline = TRUE, choices = c("Yes","No"), selected = "Yes"),
  conditionalPanel(condition="input.F_annot_auto==1",
                   radioButtons("F_ID_type",label="Unique ID Type in the Data Files", choices=c("Ensembl Gene ID", "Gene Symbol", "NCBI GeneID","UniProtKB Protein ID", "UniProt Protein Name"), inline = T, selected="Ensembl Gene ID"),
  checkboxInput("F_ID_info", "Show ID type examples", FALSE, width="90%"),
  conditionalPanel(condition="input.F_ID_info==1",
                   tags$p("The system will extract gene/protein names based on the unique IDs from your data using BioMart or UniProt database. The unique IDs from the expression and comparison data can be one of the following formats:"),
                   tags$ol(
                     tags$li("Ensembl Gene ID (e.g. ENSG00000118260, or with version number ENSG00000118260.14)"), 
                     tags$li("Gene Symbol (e.g. CREB1)"), 
                     tags$li("NCBI GeneID (e.g. 1385)"),
                     tags$li("UniProtKB Protein ID (e.g. P16220, C9J4L5, P16220-2)"), 
                     tags$li("UniProt Protein Name (e.g. CREB1_HUMAN, C9J276_HUMAN)")
                   )),
                   checkboxInput("F_fillName", "Fill in uniqueID when Gene.Name not found", TRUE),
                   checkboxInput("F_description", "Add gene/protein description", FALSE)
  ),
  
   # radioButtons("F_description",label="Add gene/protein description?", choices=c("Yes", "No"), inline = T, selected="No"),
  conditionalPanel(condition="input.F_annot_auto==0",
                   tags$p("The Gene/Protein Name csv file must have four columns: id (sequential numbers), UniqueID (match with the IDs in the expression and comparison data file), Gene.Name (official gene symbols), Protein.ID (UniProt protein IDs, or enter empty values for RNA-Seq data). Additional columns (e.g. gene biotype) can be added."),                  
                   fileInput("F_annot", "Gene/Protein Name File")),
  tags$hr(),
  actionButton("uploadData", "Submit Data")
 )
})
up_message1="The URL for the uploaded dataset will be displayed here once the files are processed."
upload_message(up_message1) 
output$upload.message <- renderText({upload_message()})

showAlert("None")

#query the BioMart martservice of one Ensembl site directly (no Ensembl REST lookups as in biomaRt::useEnsembl),
#filter values are sent in chunks of 500 like biomaRt::getBM; returns a data.frame
martQuery <- function(host, dataset, attributes, filters=NULL, values=NULL) {
  url <- paste0(host, "/biomart/martservice")
  queryXML <- function(one) {
    flt <- if (is.null(one)) "" else sprintf('<Filter name="%s" value="%s"/>', filters, paste(one, collapse=","))
    sprintf('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" completionStamp="1" datasetConfigVersion="0.6"><Dataset name="%s" interface="default">%s%s</Dataset></Query>',
            dataset, flt, paste(sprintf('<Attribute name="%s"/>', attributes), collapse=""))
  }
  readResp <- function(resp) {
    httr::stop_for_status(resp)
    lines <- strsplit(httr::content(resp, as="text", encoding="UTF-8"), "\n", fixed=TRUE)[[1]]
    if (length(lines)==0 || lines[length(lines)]!="[success]") stop("incomplete BioMart response: ", substr(paste(lines, collapse=" "), 1, 200))
    read.delim(text=paste(lines[-length(lines)], collapse="\n"), header=TRUE, sep="\t", quote="", comment.char="",
               colClasses="character", na.strings="", check.names=FALSE, col.names=attributes)
  }
  #some archive sites lose a POSTed query behind a redirect (HTTP 405, or the martview page comes back),
  #so the query is sent again as GET ?query=..., with fewer filter values per request to keep the URL short
  getQuery <- function(one) {
    sub <- if (is.null(one)) list(NULL) else split(one, ceiling(seq_along(one)/100))
    do.call(rbind, lapply(sub, function(s) readResp(httr::GET(url, query=list(query=queryXML(s)), httr::timeout(600)))))
  }
  chunks <- if (is.null(filters)) list(NULL) else split(unique(values), ceiling(seq_along(unique(values))/500))
  usePost <- TRUE
  res <- lapply(chunks, function(one) {
    if (usePost) {
      out <- tryCatch(readResp(httr::POST(url, body=list(query=queryXML(one)), encode="form", httr::timeout(600))),
                      error=function(e) {log_warn("BioMart POST query failed on ", host, ": ", conditionMessage(e), " - trying GET"); NULL})
      if (!is.null(out)) return(out)
      usePost <<- FALSE
    }
    getQuery(one)
  })
  res <- do.call(rbind, res)
  if ("entrezgene_id" %in% names(res)) res$entrezgene_id <- as.integer(res$entrezgene_id)
  return(res)
}
#BioMart query, retried on the Ensembl archive sites; returns NULL when the service cannot be reached
getBM_mirrors <- function(dataset, attributes, filters, values) {
  #www.ensembl.org moved to the new Ensembl platform (Aug 2026) without BioMart; BioMart is frozen at release 116 on the archive sites (e116, also served as the jun2026 archive); the useast/asia mirrors are retired
  for (host in c("https://e116.ensembl.org", "https://jun2026.archive.ensembl.org")) {
    res <- tryCatch(martQuery(host, dataset, attributes, filters, values), error=function(e) {
      log_warn("BioMart query failed on ", host, ": ", conditionMessage(e))
      NULL
    })
    if (!is.null(res)) {return(res)}
  }
  return(NULL)
}
#local backup annotation (db/GeneAnnotation_<species>.rds, built by gene_annotation_prep.R from a BioMart export)
getBM_local <- function(species, attributes, filters, values) {
  annot_file=str_c("db/GeneAnnotation_", species, ".rds")
  if (!file.exists(annot_file)) {return(NULL)}
  annot=readRDS(annot_file)
  res=annot[annot[[filters]] %in% values, intersect(attributes, names(annot)), drop=FALSE]
  attr(res, "ensembl_release")=attr(annot, "ensembl_release")
  return(res)
}
#Gene names for the uploaded IDs: BioMart (Ensembl 116 archive), then the local backup annotation, then g:Profiler (gconvert, no gene type)
#returns list(ProteinGeneName, note); note is "" when BioMart was used
annotate_genes <- function(IDall, species, org, ID_type, add_description, fill_name) {
  annot_species=ifelse(species %in% c("mouse", "rat"), species, "human")
  dataset=c(human="hsapiens_gene_ensembl", mouse="mmusculus_gene_ensembl", rat="rnorvegicus_gene_ensembl")[annot_species]
  EID=NULL
  if (ID_type=="Ensembl Gene ID" ) {
    filter_type="ensembl_gene_id"
    IDall_old = IDall
    IDall = stringr::str_replace(IDall, "\\.\\d+$", "")
    EID = data.frame(IDall_old, IDall)
  } else if (ID_type=="NCBI GeneID" ) { filter_type="entrezgene_id"
  } else { filter_type="external_gene_name"}
  E_attributes<-c( 'ensembl_gene_id', "external_gene_name", "gene_biotype","entrezgene_id", "chromosome_name")
  if (add_description==1) {E_attributes<-c(E_attributes, "description") }
  note=""
  output<-getBM_mirrors(dataset, attributes = E_attributes, filters = filter_type, values = unique(IDall))
  if (is.null(output)) {
    output<-getBM_local(annot_species, attributes = E_attributes, filters = filter_type, values = unique(IDall))
    if (!is.null(output)) {
      note=str_c(" Note: BioMart service is unavailable, local backup annotation (Ensembl release ", attr(output, "ensembl_release"), ") was used.")
    }
  }
  if (!is.null(output) && nrow(output)>0) {
    #Favor genes on the primary assembly (not patch/haplotype scaffolds), then protein coding genes, then IDs with smaller numbers
    if (!"chromosome_name" %in% names(output)) {output$chromosome_name=NA}
    if (!"description" %in% names(output)) {output$description=NA}
    output<-output%>%arrange(!grepl("^([0-9]+|X|Y|MT)$", chromosome_name), gene_biotype!="protein_coding", entrezgene_id, ensembl_gene_id)
    output$UniqueID=as.character(output[[filter_type]])
    ProteinGeneName<-data.frame(id=1:length(IDall), UniqueID=as.character(IDall))%>%left_join(output%>%
                        transmute(UniqueID, Gene.Name=external_gene_name, GeneType=gene_biotype, Description=sub(" \\[.*$", "", description))%>%
                        dplyr::filter(!duplicated(UniqueID)), by="UniqueID" )
  } else {
    #BioMart and the local backup gave nothing: fall back to g:Profiler, which has no gene type
    note=str_c(" Note: BioMart and the local backup annotation are unavailable, gene names are from g:Profiler (no gene type).")
    ProteinGeneName <- gconvert(query = unique(IDall), organism = org, target="ENSG", mthreshold = Inf, filter_na = TRUE) %>%
      data.frame() %>%
      transmute(UniqueID= input, Gene.Name = name, Description=sub(" \\[.*$", "", description)) %>%
      dplyr::filter(!duplicated(UniqueID))
    ProteinGeneName<-data.frame(id=1:length(IDall), UniqueID=as.character(IDall))%>%left_join(ProteinGeneName, by="UniqueID")
  }
  if (!is.null(EID)) { #map version-stripped Ensembl IDs back to the IDs in the data files
    ProteinGeneName$UniqueID=EID$IDall_old
  }
  ProteinGeneName$Protein.ID=NA
  ProteinGeneName<-ProteinGeneName%>%dplyr::select(id, UniqueID, Gene.Name, Protein.ID, dplyr::any_of("GeneType"), Description)
  if (add_description==0) {ProteinGeneName<-ProteinGeneName%>%dplyr::select(-Description)}
  if (fill_name==1) {ProteinGeneName<-ProteinGeneName%>%mutate(Gene.Name=ifelse(is.na(Gene.Name), UniqueID, Gene.Name) ) }
  if (note!="") {log_warn("Upload Data:", note)}
  return(list(ProteinGeneName=ProteinGeneName, note=note))
}

observeEvent(input$uploadData, {
  upload_message(up_message1) 
  URL_host <-(session$clientData$url_hostname)
  URL_port <- (session$clientData$url_port)
  URL_protocol<- (session$clientData$url_protocol)
  url_pathname<- (session$clientData$url_pathname)
  if (URL_port=="") {
    URL=str_c(URL_protocol,"//", URL_host) 
  } else {
    URL=str_c(URL_protocol,"//", URL_host, ":", URL_port)
  }
  if (url_pathname!="") {
    URL=str_c(URL, str_replace(url_pathname, "/$", "") )
  }
  cleanup_empty<-function(df) {
    df.empty=(is.na(df) | df=="")
    selCol=!(colSums( df.empty)==nrow(df))
    selRow=!(rowSums( df.empty)==ncol(df))
    return(df[selRow, selCol])
  }
  log_debug("Upload Data: constructed base URL: ", URL)
  #create unique project ID
  Project_name=input$F_project_name
  ProjectID=str_c("PRJ_",  make.names(Project_name) )
  if (length(ProjectID>45) ) {ProjectID=substr(ProjectID, 1, 45)}
  ProjectID=str_c(ProjectID,"_", stri_rand_strings(1,6) )
  log_info("Upload Data: processing submission '", Project_name, "' as project ", ProjectID)
  annot_note=""
  #get expression data
  withProgress(message = 'Processing...', value = 0, {
    species=input$Fspecies
    
    if (species == 'human') {
      org = 'hsapiens'
    } else if (species == 'mouse') {
      org = 'mmusculus'
    } else if (species == 'rat') {
      org = 'rnorvegicus'
    } 
    
    if (is.null(input$F_sample$datapath) &
        is.null(input$F_exp$datapath) &
        input$F_annot_auto == 1 ) {
      comp_file=input$F_comp$datapath
      if (str_detect(comp_file, "gz$") ) {comp_file=gzfile(comp_file, "rt")}
      if (str_detect(comp_file, "zip$") ) {
        fnames = as.character(unzip(comp_file, list = TRUE)$Name)
        comp_file=unz(comp_file, fnames[1])
      }
      
      file_ext <- tools::file_ext(comp_file)
      if (file_ext == "csv") {
        results_long=read.csv(comp_file, header=T, check.names=F)
      } else if (file_ext == "txt" || file_ext == "tsv") {
        results_long=read.table(comp_file, header=T, check.names=F)
      }
      results_long=cleanup_empty(results_long) 
      IDs2=results_long$UniqueID
      
      IDall= unique(IDs2) 
      IDall=IDall[!is.na(IDall)] 
      IDall=IDall[!(IDall=="")]
      
      # if (input$F_ID_type=="Ensembl Gene ID" ) {
      #   IDall_old = IDall
      #   IDall = stringr::str_replace(IDall, "\\.\\d+$", "")
      #   EID = data.frame(IDall_old, IDall)
      # }
      
      setProgress(0.1, detail = "Data files loaded. Work on Gene/Protein Name..."); Sys.sleep(0.1)
      
      if (str_detect(input$F_ID_type, "UniProt") ) { #protein name match
        if (input$F_ID_type=="UniProtKB Protein ID" ) {
          ProteinGeneName <- gconvert(query = IDall, organism = org, target="ENSG", mthreshold = Inf, filter_na = TRUE) %>%
            data.frame() %>% 
            transmute(id = input_number, UniqueID= input, Gene.Name = name, Protein.ID=input, Description=sub(" \\[.*$", "", description)) %>%
            dplyr::filter(!duplicated(UniqueID))
        } else {
          ProteinInfo<-readRDS('db/ProteinInfo.rds') %>% mutate(Gene_Name=str_replace(Gene_Name, " .+", "")) #replace space, as UniProt put alias here
          ProteinGeneName <- data.frame(id=1:length(IDall), UniqueID=IDall) %>% 
            left_join(ProteinInfo %>% 
                        transmute(UniqueID=UniProtKB.ID, Gene.Name=Gene_Name, Protein.ID=UniProtKB.AC, Description=Protein_Name) %>% 
                        dplyr::filter(!duplicated(UniqueID)) )
        } 
        if (input$F_description==0) { ProteinGeneName <- ProteinGeneName %>% dplyr::select(-Description)} 
        if (input$F_fillName==1) {ProteinGeneName<-ProteinGeneName%>%mutate(Gene.Name=ifelse(is.na(Gene.Name), UniqueID, Gene.Name) ) } 
        setProgress(0.2, detail = "Loaded Protein Names"); Sys.sleep(0.1)
      } else { #gene
        log_debug("Upload Data: converting IDs to ", species, " gene names for project ", ProjectID)
        setProgress(0.1, detail = "Connecting to BioMart, converting IDs to gene names..."); Sys.sleep(0.1)
        annot_res <- annotate_genes(IDall, species, org, input$F_ID_type, input$F_description, input$F_fillName)
        ProteinGeneName <- annot_res$ProteinGeneName
        annot_note <- annot_res$note
        if (annot_note!="") {showNotification(str_trim(annot_note), type="warning", duration=NULL)}
        setProgress(0.3, detail = "Loaded Gene Names. Generate RData file..."); Sys.sleep(0.1)
      }
      
      strOut=str_c("unlisted/", ProjectID, ".RData")
      save(results_long, ProteinGeneName, file=strOut)
      log_info("Upload Data: saved ", strOut)
      
      setProgress(1.6, detail ="Rdata file is created. Finished!")
      
      #Load the data as an unlisted project
      #browser()
      unlisted_project<-data.frame(Name=Project_name,  ShortName=Project_name, 
                                   ProjectID, Species=species)
      write.csv(unlisted_project, str_c("unlisted/", ProjectID, ".csv") )
      unlisted_project=read.csv(str_c("unlisted/", ProjectID, ".csv"))
      reset_exp_unit()
      ProjectInfo$ProjectID=ProjectID
      ProjectInfo$Name=unlisted_project$Name
      ProjectInfo$Species=unlisted_project$Species
      ProjectInfo$ShortName=unlisted_project$ShortName
      ProjectInfo$file1= paste("unlisted/",  ProjectID, ".RData", sep = "")  #data file
    } else {
      MetaData=read.csv(input$F_sample$datapath, header=T, check.names=F)
      MetaData=cleanup_empty(MetaData)
      
      exp_file=input$F_exp$datapath
      if (str_detect(exp_file, "gz$") ) {exp_file=gzfile(exp_file, "rt")}
      if (str_detect(exp_file, "zip$") ) {
        fnames = as.character(unzip(exp_file, list = TRUE)$Name)
        exp_file=unz(exp_file, fnames[1])
      }
      data_wide=read.csv(exp_file, row.name=1, header=T, check.names=F)
      data_wide[!is.finite(as.matrix(data_wide))] <- NA
      data_wide=cleanup_empty(data_wide)
      IDs=rownames(data_wide);
      
      comp_file=input$F_comp$datapath
      if (str_detect(comp_file, "gz$") ) {comp_file=gzfile(comp_file, "rt")}
      if (str_detect(comp_file, "zip$") ) {
        fnames = as.character(unzip(comp_file, list = TRUE)$Name)
        comp_file=unz(comp_file, fnames[1])
      }
      
      results_long=read.csv(comp_file, header=T, check.names=F)
      results_long=cleanup_empty(results_long) 
      IDs2=results_long$UniqueID
      
      IDall= unique(c(IDs, IDs2)) 
      IDall=IDall[!is.na(IDall)] 
      IDall=IDall[!(IDall=="")] 
      
      setProgress(0.1, detail = "Data files loaded. Work on Gene/Protein Name..."); Sys.sleep(0.1)
      #get gene or protein name
      #browser() #bebug
      if (input$F_annot_auto==0) {
        ProteinGeneName=read.csv(input$F_annot$datapath)
        ProteinGeneName=cleanup_empty(ProteinGeneName)
        ProteinGeneName<-ProteinGeneName%>%dplyr::filter(UniqueID %in% IDall)
        
        if (!"Protein.ID" %in% names(ProteinGeneName)) {ProteinGeneName$Protein.ID=NA} #Add Protein.ID column as it is required for certain tools.
        setProgress(0.3, detail = "Loaded Gene Names. Generate RData file..."); Sys.sleep(0.1)
      } else {
        if (str_detect(input$F_ID_type, "UniProt") ) { #protein name match
          if (input$F_ID_type=="UniProtKB Protein ID" ) {
            ProteinGeneName <- gconvert(query = IDall, organism = org, target="ENSG", mthreshold = Inf, filter_na = TRUE) %>%
              data.frame() %>% 
              transmute(id = input_number, UniqueID= input, Gene.Name = name, Protein.ID=input, Description=sub(" \\[.*$", "", description)) %>%
              dplyr::filter(!duplicated(UniqueID))
          } else {
            ProteinInfo<-readRDS('db/ProteinInfo.rds') %>% mutate(Gene_Name=str_replace(Gene_Name, " .+", "")) #replace space, as UniProt put alias here
            ProteinGeneName <- data.frame(id=1:length(IDall), UniqueID=IDall) %>% 
              left_join(ProteinInfo %>% 
                          transmute(UniqueID=UniProtKB.ID, Gene.Name=Gene_Name, Protein.ID=UniProtKB.AC, Description=Protein_Name) %>% 
                          dplyr::filter(!duplicated(UniqueID)) )
          } 
          if (input$F_description==0) { ProteinGeneName <- ProteinGeneName %>% dplyr::select(-Description)} 
          if (input$F_fillName==1) {ProteinGeneName<-ProteinGeneName%>%mutate(Gene.Name=ifelse(is.na(Gene.Name), UniqueID, Gene.Name) ) } 
          setProgress(0.2, detail = "Loaded Protein Names"); Sys.sleep(0.1)
        } else { #gene
          log_debug("Upload Data: converting IDs to ", species, " gene names for project ", ProjectID)
          setProgress(0.1, detail = "Connecting to BioMart, converting IDs to gene names..."); Sys.sleep(0.1)
          annot_res <- annotate_genes(IDall, species, org, input$F_ID_type, input$F_description, input$F_fillName)
          ProteinGeneName <- annot_res$ProteinGeneName
          annot_note <- annot_res$note
          if (annot_note!="") {showNotification(str_trim(annot_note), type="warning", duration=NULL)}
          setProgress(0.3, detail = "Loaded Gene Names. Generate RData file..."); Sys.sleep(0.1)
        }
      }
      
      #now process data
      data_long <- reshape2::melt(as.matrix(data_wide))
      colnames(data_long) <- c("UniqueID","sampleid","expr")
      data_long<-data_long%>%mutate(sampleid=as.character(sampleid))
      data_long <- data_long%>%left_join(MetaData%>%dplyr::select(sampleid, group) )
      
      groups=sort(unique(MetaData$group))
      tests=sort(unique(results_long$test))
      if (!("ComparePairs" %in% names(MetaData))) {
        MetaData$ComparePairs=""; MetaData$ComparePairs[1:length(tests)]=tests
      }
      if (!("Order" %in% names(MetaData))) {
        MetaData$Order=""; MetaData$Order[1:length(groups)]=groups
      }
      #browser() #bebug
      data_results <- ProteinGeneName[,c("id", "UniqueID","Gene.Name","Protein.ID")]%>%
        left_join(data.frame(UniqueID=rownames(data_wide), Intensity=apply(data_wide,1,mean,na.rm=TRUE))%>%dplyr::filter(!duplicated(UniqueID)))
      sinfo1<-data.frame(sampleid=names(data_wide))%>%left_join(MetaData%>%dplyr::select(sampleid, group))
      for(grp in unique(sinfo1$group) ){
        subdata<-data.frame(UniqueID=rownames(data_wide), t(apply(data_wide[,sinfo1$group==grp, drop=FALSE],1,function(x)return(setNames(c(mean(x,na.rm=TRUE),sd(x,na.rm=TRUE)),paste(grp,c("Mean","sd"),sep="_"))))), check.names=FALSE )
        data_results<-data_results%>%left_join(subdata%>%dplyr::filter(!duplicated(UniqueID)))
      }
      for (ctr in tests) {
        subdata<-results_long%>%dplyr::filter(test==ctr)%>%dplyr::select(UniqueID, logFC, P.Value, Adj.P.Value)
        names(subdata)[2:4]=str_c(ctr, "_", names(subdata)[2:4])
        data_results<-data_results%>%left_join(subdata%>%dplyr::filter(!duplicated(UniqueID)))
      }
      
      strOut=str_c("unlisted/", ProjectID, ".RData")
      save(data_long,data_results,data_wide,MetaData,ProteinGeneName,results_long,file=strOut)
      log_info("Upload Data: saved ", strOut)
      setProgress(0.5, detail ="Rdata files created. Now working on network, this may take a while...")

      #network
      #if data_wide has many genes, trim down to 10K
      minCol=max(round(ncol(data_wide)/2), 2)
      data_wide <- data_wide[rowSums(!is.na(data_wide)) >= minCol, ]
      if (nrow(data_wide)>10000 ) {
        dataSD=apply(data_wide, 1, function(x) sd(x,na.rm=T))
        dataM=rowMeans(data_wide)
        diff=dataSD/(dataM+median(dataM))
        data_wide=data_wide[order(diff, decreasing=TRUE)[1:10000], ]
        log_info("Upload Data: reduced gene size to 10K for project ", ProjectID)
      }

      log_debug("Upload Data: computing correlation network for project ", ProjectID)
      system.time(cor_res <- Hmisc::rcorr(as.matrix(t(data_wide))) ) #120 seconds
      cormat <- cor_res$r
      pmat <- cor_res$P
      ut <- upper.tri(cormat)
      network <- tibble (
        from = rownames(cormat)[row(cormat)[ut]],
        to = rownames(cormat)[col(cormat)[ut]],
        cor  = signif(cormat[ut], 2),
        p = signif(pmat[ut], 2),
        direction = as.integer(sign(cormat[ut]))
      )
      log_debug("Upload Data: ", ProjectID, " raw network size ", nrow(network))
      network <- network %>% mutate_if(is.factor, as.character) %>%
        dplyr::filter(!is.na(cor) & abs(cor) > 0.7 & p < 0.05)
      if (nrow(network)>2e6) {
        network <- network %>% mutate_if(is.factor, as.character) %>%
          dplyr::filter(!is.na(cor) & abs(cor) > 0.8 & p < 0.005)
      }
      if (nrow(network)>2e6) {
        network <- network %>% mutate_if(is.factor, as.character) %>%
          dplyr::filter(!is.na(cor) & abs(cor) > 0.85 & p < 0.005)
      }
      log_info("Upload Data: ", ProjectID, " final network size ", nrow(network))

      save(network,file=str_c("unlisted/", ProjectID, "_network.RData") )
      setProgress(1.6, detail =str_c("Finished computing network. Final nodes: ", nrow(network)))
      
      #Load the data as an unlisted project
      #browser()
      unlisted_project<-data.frame(Name=Project_name,  ShortName=Project_name, 
                                   ProjectID, Species=species)
      write.csv(unlisted_project, str_c("unlisted/", ProjectID, ".csv") )
      unlisted_project=read.csv(str_c("unlisted/", ProjectID, ".csv"))
      reset_exp_unit()
      ProjectInfo$ProjectID=ProjectID
      ProjectInfo$Name=unlisted_project$Name
      ProjectInfo$Species=unlisted_project$Species
      ProjectInfo$ShortName=unlisted_project$ShortName
      ProjectInfo$file1= paste("unlisted/",  ProjectID, ".RData", sep = "")  #data file
      ProjectInfo$file2= paste("unlisted/", ProjectID, "_network.RData", sep = "") #Correlation results
      ProjectInfo$file3= paste("unlisted/wgcna_", ProjectID, ".RData", sep = "") #place holder for wgcna results, not generated at this time
    }
    
    log_info("Upload Data: finished processing data files for project ", ProjectID)
    up_message2=str_c("The direct URL for the uploaded dataset is: ", URL, "/?unlisted=", ProjectID, annot_note)
    upload_message(up_message2) 
    showAlert(str_c(URL, "/?unlisted=", ProjectID))
  })
  
#  alert(str_c("Data files processed successfully; please go to another tab to start using the system. In the future, you can use the following URL to access this dataset: ",URL, "/?unlisted=", ProjectID, " (this URL is also listed under the submit button of this page. Copy the URL and save it for future use." ) )
})

observe({
  Sys.sleep(0.5)
  if (str_detect(showAlert(), "unlisted") ){
    alert(str_c("Data files processed successfully; please go to another tab to start using the system. A direct URL to access this dataset will be shown below the Submit Data button of this page. Copy the URL and save it for future use." ) )
    showAlert("None") 
  }
})


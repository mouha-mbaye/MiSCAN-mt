# Exact source definitions used by Frozen v3; see the export manifest.

yaml_scalar <- function(x) {
  x <- trimws(x)
  if (x %in% c("true","false")) return(x=="true")
  if (x %in% c("null","~")) return(NULL)
  if (grepl("^-?[0-9]+(?:[.][0-9]+)?$",x)) return(as.numeric(x))
  if (startsWith(x,"[")&&endsWith(x,"]")) return(lapply(strsplit(substr(x,2,nchar(x)-1),",",fixed=TRUE)[[1]],yaml_scalar))
  if ((startsWith(x,"\"")&&endsWith(x,"\""))||(startsWith(x,"'")&&endsWith(x,"'"))) return(substr(x,2,nchar(x)-1))
  x
}

read_yaml_portable <- function(path) {
  if(requireNamespace("yaml",quietly=TRUE)) return(yaml::read_yaml(path))
  lines<-readLines(path,warn=FALSE);lines<-lines[!grepl("^[[:space:]]*(#|$)",lines)]
  root<-list();paths<-list(character())
  get_nested<-function(obj,keys){for(k in keys)obj<-obj[[k]];obj}
  set_nested<-function(obj,keys,value){if(length(keys)==1L){obj[[keys]]<-value;return(obj)};head<-keys[1];child<-obj[[head]];if(is.null(child))child<-list();obj[[head]]<-set_nested(child,keys[-1],value);obj}
  for(line in lines){indent<-nchar(sub("^( *)[^ ].*$","\\1",line));if(indent%%2L)stop("YAML indentation must use multiples of two spaces");level<-indent%/%2L;text<-trimws(line)
    if(startsWith(text,"- ")){parent<-paths[[level+1L]];current<-get_nested(root,parent);current[[length(current)+1L]]<-yaml_scalar(sub("^- +","",text));root<-set_nested(root,parent,current);next}
    if(!grepl("^[A-Za-z0-9_]+:",text))stop("Unsupported YAML syntax: ",text);key<-sub(":.*$","",text);raw<-sub("^[^:]+:[[:space:]]*","",text);parent<-if(level==0L)character()else paths[[level+1L]];keys<-c(parent,key);root<-set_nested(root,keys,if(nzchar(raw))yaml_scalar(raw)else list());paths[[level+2L]]<-keys
  };root
}

v2_quality_model <- function(grid,name) {
  model<-grid$quality_models[[as.character(name)]];if(is.null(model))stop("Unknown v2 quality model: ",name);model
}

frozen_v3_detection_spec <- function(config) {
  stopifnot(config$version == 3, config$selected_source_config_id == "V2_154")
  none <- function(x) if (identical(as.character(x), "none")) NULL else as.numeric(x)
  list(
    config=data.frame(config_id=config$selected_source_config_id,
      quality_model=as.character(config$candidate$quality_model),
      exact_PLOC_minor_fraction_threshold=as.numeric(config$candidate$exact_PLOC_minor_fraction_threshold),
      maximum_background_to_exact_minor_ratio=as.numeric(config$candidate$maximum_background_to_exact_minor_ratio),
      minimum_distance_from_analysis_edge=as.numeric(config$candidate$minimum_distance_from_analysis_edge),
      stringsAsFactors=FALSE),
    grid=list(
      quality_models=setNames(list(list(
        minimum_local_median_quality=as.numeric(config$candidate$minimum_local_median_quality),
        minimum_read_analysis_region_mean_quality=as.numeric(config$candidate$minimum_read_analysis_region_mean_quality),
        candidate_minimum_base_quality=none(config$candidate$candidate_minimum_base_quality),
        high_confidence_minimum_base_quality=none(config$high_confidence$high_confidence_minimum_base_quality)
      )), as.character(config$candidate$quality_model)),
      fixed=list(maximum_exact_PLOC_minor_fraction=as.numeric(config$candidate$maximum_exact_PLOC_minor_fraction)),
      high_confidence=list(
        minimum_exact_PLOC_minor_fraction=as.numeric(config$high_confidence$minimum_exact_PLOC_minor_fraction),
        minimum_local_median_quality=as.numeric(config$high_confidence$minimum_local_median_quality),
        minimum_read_analysis_region_mean_quality=as.numeric(config$high_confidence$minimum_read_analysis_region_mean_quality),
        repeats_allowed=isTRUE(config$high_confidence$repeats_allowed))))
}

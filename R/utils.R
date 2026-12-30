`%||%` <- function(a, b) if (!is.null(a)) a else b

.merge_aes <- function(default_mapping = NULL, user_mapping = NULL){
    d_list <- if (is.null(default_mapping)) list() else as.list(default_mapping)
    u_list <- if (is.null(user_mapping)) list() else as.list(user_mapping)
    merged <- d_list
    for (nm in names(u_list)){
        merged[[nm]] <- u_list[[nm]]
    }
    if (length(merged) == 0L){
        return(ggplot2::aes())
    }
    keep <- !vapply(merged, function(q){
        is.null(q) || (rlang::is_quosure(q) && rlang::quo_is_null(q))
    }, logical(1))
    merged <- merged[keep]
    if (length(merged) == 0L){
        return(ggplot2::aes())
    }
    rlang::inject(ggplot2::aes(!!!merged))
}

.check_aes_mapping <- function(object, mapping = NULL, data, prefix='label', aes.character = "colour"){
    if (prefix %in% colnames(data)){
        default_mapping <- rlang::inject(
            ggplot2::aes(!!aes.character := !!rlang::sym(prefix))
        )
    }else{
        if (is.null(mapping) || !aes.character %in% names(mapping)){
            cli::cli_warn(c("'{prefix}' is not in the column name metadata of {.cls {class(object)}}.",
                           "You can set `mapping = aes({aes.character} = AnnotationColumnName)` manually."))   
        }
        default_mapping <- ggplot2::aes()
    }

    mapping <- .merge_aes(default_mapping, mapping)
    return(mapping)
}


.add_aes_ <- function(x, object, data, prefix = 'label', aes.character = 'x'){
    if (is.null(x) || !aes.character %in% names(x)){
        if (prefix %in% colnames(data)){
            new.aes <- rlang::inject(
                ggplot2::aes(!!aes.character := !!rlang::sym(prefix))
            )
        }else{
            cli::cli_abort(c("'{prefix}' is not in the column name of metadata of {.cls {class(object)}}",
                             "You can set `mapping = aes({aes.character} = XXX)` manually."), call=NULL)
        }
        x <- .merge_aes(new.aes, x)
    }
    return(x)
}

.add_aes <- function(x, object, data, prefix = c('label', 'value'), aes.character = c('x', 'y')){
    for (i in seq_along(prefix)){
        x <- .add_aes_(x, object, data, prefix = prefix[i], aes.character = aes.character[i])
    }
    return(x)
}


.add_class <- function(x, clsnm){
    old <- class(x)
    if (clsnm %in% old){
        return(x)
    }
    class(x) <- c(unique(clsnm), unique(old))
    return(x)
}

.set_label_levels <- function(data, plot, lab.text){
    lab.levels <- levels(plot$data[[lab.text]])
    if (!is.null(lab.levels)){
        data[[lab.text]] <- factor(data[[lab.text]], levels=lab.levels)
    }
    return(data)
}

.set_inherit.aes <- function(x){
    if (!'inherit.aes' %in% names(x)){
        x$inherit.aes <- FALSE
    }
    return(x)
}

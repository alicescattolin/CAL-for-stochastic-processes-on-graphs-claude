

# ---- brain plot of one value per Yeo-17 network ------------------------
#
# Surface plot of the Schaefer 2018 400-parcel / 17-network atlas, each parcel coloured by the value
# of its network, with the network borders outlined. Default layout (2 x 2):
#   medial-left  | medial-right
#   lateral-left | lateral-right
#
# Needs: ggplot2, dplyr, sf, ggsegSchaefer (ggsegverse release, where schaefer17_400() is a function),
#        ggseg.formats.
#
# Usage
#   tmpl <- brain_yeo_template()                       # once (slowest step: merges parcels into networks)
#   plot_brain_yeo(ndf, net.names, template = tmpl)    # numeric value per network
#   plot_brain_yeo(net.names, net.names, template = tmpl, colours = net_cols,
#                  legend_title = "Yeo 17 network")     # categorical: network membership

library(ggplot2)
library(dplyr)
library(sf)


.yeo_grid_offsets <- function(x, row_var, col_var, row_order, col_order, gap){
  # shift (dx, dy) of each hemisphere x view block so that it is centred in its cell of the grid
  # rows = values of x[[row_var]] in row_order (top to bottom),
  # columns = values of x[[col_var]] in col_order (left to right); row_var, col_var = "hemi" or "view"
  key = paste(x$hemi, x$view, sep = "|")
  idx = split(seq_len(nrow(x)), key)
  bb  = t(sapply(idx, function(i)
    setNames(as.numeric(st_bbox(st_geometry(x)[i])), c("xmin", "ymin", "xmax", "ymax"))))
  first = sapply(idx, `[`, 1)                           # one row of x per block
  rv  = as.character(x[[row_var]][first])
  cv  = as.character(x[[col_var]][first])
  cw  = max(bb[, "xmax"] - bb[, "xmin"]) * (1 + gap)    # cell width
  ch  = max(bb[, "ymax"] - bb[, "ymin"]) * (1 + gap)    # cell height
  off = data.frame(key = rownames(bb),
                   dx  =  (match(cv, col_order) - 1) * cw - (bb[, "xmin"] + bb[, "xmax"]) / 2,
                   dy  = -(match(rv, row_order) - 1) * ch - (bb[, "ymin"] + bb[, "ymax"]) / 2)
  attr(off, "grid") = list(cw = cw, ch = ch)
  off
}

.yeo_shift <- function(x, off){
  o = off[match(paste(x$hemi, x$view, sep = "|"), off$key), ]
  st_geometry(x) = st_sfc(mapply(function(g, dx, dy) g + c(dx, dy),
                                 st_geometry(x), o$dx, o$dy, SIMPLIFY = FALSE))
  x
}


brain_yeo_template <- function(atlas = NULL,
                               views = c("medial", "lateral"),
                               rows = c("view", "hemi"),
                               hemi_order = c("left", "right"), view_order = NULL,
                               gap = 0.1, eps_rel = 0.001){

  # Geometry used by plot_brain_yeo(). Computed once, reusable for any number of plots.
  #
  # atlas      :  ggseg atlas; NULL (default) = ggsegSchaefer::schaefer17_400()
  # views      :  views to draw, among those of the atlas ("lateral", "medial", "inferior", "superior");
  #               NULL = all the views that contain network parcels
  # rows       :  "view" (default): one row per view, one column per hemisphere, i.e. with the defaults
  #                 medial-left  | medial-right
  #                 lateral-left | lateral-right
  #               "hemi": one row per hemisphere, one column per view
  # hemi_order :  order of the hemispheres (left to right if rows = "view", top to bottom if rows = "hemi")
  # view_order :  order of the views (top to bottom if rows = "view", left to right if rows = "hemi");
  #               NULL = order of `views`
  # gap        :  space between the views, as a fraction of the largest view
  # eps_rel    :  the parcels are enlarged by eps_rel * (width of the atlas with all its views) before
  #               being merged into networks, and the networks shrunk back by the same amount: this closes
  #               the tiny gaps between parcels that otherwise show as dots inside the network outlines.
  #               Increase it if dots remain; lower it if the outlines look rounded.
  #
  # OUTPUT
  #   list(brain   = sf, one row per parcel x view, column `network` (NA for non-network geometry),
  #        outline = sf, one row per network x hemisphere x view,
  #        col_lab, row_lab = positions and text of the column and row titles,
  #        networks = network names found in the atlas)

  rows = match.arg(rows)
  if(is.null(atlas)) atlas = ggsegSchaefer::schaefer17_400()

  brain = ggseg.formats::atlas_sf(atlas)
  class(brain) = setdiff(class(brain), "ggseg_sf")

  # network of each parcel, from labels such as "lh_17Networks_LH_DefaultA_PFCm_1"
  net = sub("^.*Networks_[LR]H_([A-Za-z]+)_.*$", "\\1", brain$label)
  brain$network = ifelse(net == brain$label, NA, net)            # no match: not a network parcel

  # context geometry (e.g. medial wall) has no hemisphere in the atlas core: take it from the label
  brain$hemi = ifelse(is.na(brain$hemi),
                      ifelse(grepl("^lh", brain$label), "left", "right"), brain$hemi)

  # views with network parcels; gap-closing distance from the full atlas, so that it does not depend
  # on how many views are drawn
  views_used = unique(brain$view[!is.na(brain$network)])
  brain = brain[brain$view %in% views_used, ]
  eps = eps_rel * diff(as.numeric(st_bbox(brain)[c("xmin", "xmax")]))

  # keep the requested views
  if(is.null(views)) views = views_used
  if(!all(views %in% views_used))
    stop("views must be among: ", paste(views_used, collapse = ", "))
  brain = brain[brain$view %in% views, ]
  if(is.null(view_order)) view_order = views
  if(!all(views %in% view_order))
    stop("view_order must contain all of: ", paste(views, collapse = ", "))

  # network outlines: union of the parcels of each network, per hemisphere and view
  outline = brain |>
    filter(!is.na(network)) |>
    group_by(network, hemi, view) |>
    summarise(geometry = st_union(st_buffer(geometry, eps)), .groups = "drop") |>
    mutate(geometry = st_buffer(geometry, -eps))

  # grid layout
  if(rows == "view"){
    row_var = "view"; row_order = view_order; row_text = tools::toTitleCase(view_order)
    col_var = "hemi"; col_order = hemi_order; col_text = tools::toTitleCase(hemi_order)
  } else {
    row_var = "hemi"; row_order = hemi_order; row_text = tools::toTitleCase(hemi_order)
    col_var = "view"; col_order = view_order; col_text = tools::toTitleCase(view_order)
  }
  off = .yeo_grid_offsets(brain, row_var, col_var, row_order, col_order, gap)
  gr  = attr(off, "grid")
  brain   = .yeo_shift(brain, off)
  outline = .yeo_shift(outline, off)

  col_lab = data.frame(x = (seq_along(col_order) - 1) * gr$cw, y = 0.55 * gr$ch,
                       label = col_text)
  row_lab = data.frame(x = -0.47 * gr$cw, y = -(seq_along(row_order) - 1) * gr$ch,
                       label = row_text)

  list(brain = brain, outline = outline, col_lab = col_lab, row_lab = row_lab,
       networks = sort(unique(na.omit(brain$network))))
}


plot_brain_yeo <- function(y, net.names, template = NULL,
                           title = NULL,
                           subtitle = NULL,
                           legend_title = NULL,
                           scale = c("diverging", "sequential", "viridis"),
                           midpoint = 0, limits = NULL,
                           colours = NULL,
                           na_col = "grey90",
                           outline_col = "grey30", outline_lwd = 0.4,
                           label_size = 3.5, legend_rows = 3,
                           title_size = NULL, subtitle_size = NULL,
                           legend_title_size = NULL){

  # Brain plot with every parcel coloured by the value of y for its network.
  #
  # y            :  [ k ] one value per network, y[i] for network net.names[i].
  #                 numeric -> continuous colour scale; character/factor -> one colour per level
  # net.names    :  [ k ] Yeo-17 network names, e.g. "VisCent", "DefaultA", "TempPar".
  #                 Networks of the atlas not in net.names are drawn in na_col.
  # template     :  output of brain_yeo_template(); NULL = built here (slower when making many plots)
  # title        :  plot title (default: none)
  # legend_title :  title of the legend (default: the name of the y argument)
  # scale        :  numeric y only.
  #                 "diverging" (default): blue - white - red with white at `midpoint`, as heatmap_Wbar()
  #                 "sequential": white - red (for y >= 0)
  #                 "viridis": viridis colour map
  # midpoint     :  value drawn in white by scale = "diverging"
  # limits       :  c(lo, hi) of the colour scale, e.g. the same for several plots; NULL = from y.
  #                 Values outside are drawn at the nearest limit.
  # colours      :  categorical y only: colours named by level (e.g. net_cols); NULL = default hues
  # na_col       :  colour of parcels with no value (networks missing from net.names, medial wall)
  # outline_col, outline_lwd : colour and width of the network outlines (outline_col = NA: none)
  # label_size   :  text size (mm, as geom_text) of the column (view) and row (hemisphere) titles
  #                 and of the legend entries (network names, colour-bar numbers)
  # title_size, subtitle_size : font size (pt) of the title and the subtitle; NULL = theme default
  # legend_title_size : font size (pt) of the legend title; NULL = theme default
  # legend_rows  :  categorical y only: number of rows of the legend
  #
  # OUTPUT
  #   ggplot object.

  if(is.null(legend_title)) legend_title = deparse(substitute(y))
  scale = match.arg(scale)
  if(length(y) != length(net.names)) stop("y and net.names must have the same length")
  if(anyDuplicated(net.names)) stop("net.names has duplicated names")
  if(is.null(template)) template = brain_yeo_template()

  unknown = setdiff(net.names, template$networks)
  if(length(unknown))
    warning("not networks of the atlas (ignored): ", paste(unknown, collapse = ", "))

  brain = template$brain
  brain$value = y[match(brain$network, net.names)]          # NA for parcels without a value

  p = ggplot() +
    geom_sf(data = brain, aes(fill = value), colour = NA) +
    {if(!is.na(outline_col))
      geom_sf(data = template$outline, fill = NA, colour = outline_col, linewidth = outline_lwd)} +
    geom_text(data = template$col_lab, aes(x, y, label = label), size = label_size) +
    geom_text(data = template$row_lab, aes(x, y, label = label), size = label_size, hjust = 1) +
    coord_sf(datum = NA, clip = "off") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = title_size),
          plot.subtitle = element_text(hjust = 0.5, size = subtitle_size),
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.title.position = "top",
          legend.title = element_text(size = legend_title_size),
          legend.text = element_text(size = label_size * .pt))   # same size as the view / hemisphere titles

  if(is.numeric(y)){
    p = p +
      switch(scale,
             diverging  = scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                                               midpoint = midpoint, limits = limits,
                                               oob = scales::squish, na.value = na_col,
                                               name = legend_title),
             sequential = scale_fill_gradient(low = "white", high = "red", limits = limits,
                                              oob = scales::squish, na.value = na_col,
                                              name = legend_title),
             viridis    = scale_fill_viridis_c(limits = limits, oob = scales::squish,
                                               na.value = na_col, name = legend_title)) +
      theme(legend.key.width = unit(2, "cm"),
            legend.key.height = unit(1.2 * label_size * .pt, "pt"))
  } else {
    lev = if(is.factor(y)) levels(y) else unique(as.character(y))
    p = p +
      {if(is.null(colours))
        scale_fill_hue(breaks = lev, na.value = na_col, name = legend_title)
       else
        scale_fill_manual(values = colours, breaks = lev, na.value = na_col, name = legend_title)} +
      guides(fill = guide_legend(nrow = legend_rows, byrow = TRUE)) +
      theme(legend.key.size = unit(1.2 * label_size * .pt, "pt"))   # colour squares ~ text height
  }

  if(!is.null(title) || !is.null(subtitle)) p = p + labs(title = title, subtitle = subtitle)
  p
}

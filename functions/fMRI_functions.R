

# ---- brain plot of one value per Yeo-17 network ------------------------
#
# Surface plot of the Schaefer 2018 400-parcel / 17-network atlas, each parcel coloured by the value
# of its network, with the network borders outlined. Layout: rows = hemisphere, columns = view.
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


.yeo_grid_offsets <- function(x, hemi_order, view_order, gap){
  # shift (dx, dy) of each hemisphere x view block so that it is centred in its cell of the grid
  # rows = hemi_order (top to bottom), columns = view_order (left to right)
  idx = split(seq_len(nrow(x)), paste(x$hemi, x$view, sep = "|"))
  bb  = t(sapply(idx, function(i)
    setNames(as.numeric(st_bbox(st_geometry(x)[i])), c("xmin", "ymin", "xmax", "ymax"))))
  hv  = do.call(rbind, strsplit(rownames(bb), "|", fixed = TRUE))
  cw  = max(bb[, "xmax"] - bb[, "xmin"]) * (1 + gap)    # cell width
  ch  = max(bb[, "ymax"] - bb[, "ymin"]) * (1 + gap)    # cell height
  off = data.frame(key = rownames(bb),
                   dx  =  (match(hv[, 2], view_order) - 1) * cw - (bb[, "xmin"] + bb[, "xmax"]) / 2,
                   dy  = -(match(hv[, 1], hemi_order) - 1) * ch - (bb[, "ymin"] + bb[, "ymax"]) / 2)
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
                               hemi_order = c("left", "right"), view_order = NULL,
                               gap = 0.1, eps_rel = 0.001){

  # Geometry used by plot_brain_yeo(). Computed once, reusable for any number of plots.
  #
  # atlas      :  ggseg atlas; NULL (default) = ggsegSchaefer::schaefer17_400()
  # hemi_order :  order of the rows (hemispheres), top to bottom
  # view_order :  order of the columns (views), left to right; NULL = order in the atlas.
  #               Only views that contain network parcels are kept.
  # gap        :  space between the views, as a fraction of the largest view
  # eps_rel    :  the parcels are enlarged by eps_rel * (width of the atlas) before being merged into
  #               networks, and the networks shrunk back by the same amount: this closes the tiny gaps
  #               between parcels that otherwise show as dots inside the network outlines. Increase it
  #               if dots remain; lower it if the outlines look rounded.
  #
  # OUTPUT
  #   list(brain   = sf, one row per parcel x view, column `network` (NA for non-network geometry),
  #        outline = sf, one row per network x hemisphere x view,
  #        col_lab, row_lab = positions and text of the column and row titles,
  #        networks = network names found in the atlas)

  if(is.null(atlas)) atlas = ggsegSchaefer::schaefer17_400()

  brain = ggseg.formats::atlas_sf(atlas)
  class(brain) = setdiff(class(brain), "ggseg_sf")

  # network of each parcel, from labels such as "lh_17Networks_LH_DefaultA_PFCm_1"
  net = sub("^.*Networks_[LR]H_([A-Za-z]+)_.*$", "\\1", brain$label)
  brain$network = ifelse(net == brain$label, NA, net)            # no match: not a network parcel

  # context geometry (e.g. medial wall) has no hemisphere in the atlas core: take it from the label
  brain$hemi = ifelse(is.na(brain$hemi),
                      ifelse(grepl("^lh", brain$label), "left", "right"), brain$hemi)

  # keep only the views with network parcels
  views_used = unique(brain$view[!is.na(brain$network)])
  brain = brain[brain$view %in% views_used, ]
  if(is.null(view_order)) view_order = views_used
  if(!all(views_used %in% view_order))
    stop("view_order must contain all of: ", paste(views_used, collapse = ", "))

  # network outlines: union of the parcels of each network, per hemisphere and view
  eps = eps_rel * diff(as.numeric(st_bbox(brain)[c("xmin", "xmax")]))
  outline = brain |>
    filter(!is.na(network)) |>
    group_by(network, hemi, view) |>
    summarise(geometry = st_union(st_buffer(geometry, eps)), .groups = "drop") |>
    mutate(geometry = st_buffer(geometry, -eps))

  # grid layout
  off = .yeo_grid_offsets(brain, hemi_order, view_order, gap)
  gr  = attr(off, "grid")
  brain   = .yeo_shift(brain, off)
  outline = .yeo_shift(outline, off)

  col_lab = data.frame(x = (seq_along(view_order) - 1) * gr$cw, y = 0.55 * gr$ch,
                       label = tools::toTitleCase(view_order))
  row_lab = data.frame(x = -0.55 * gr$cw, y = -(seq_along(hemi_order) - 1) * gr$ch,
                       label = paste(tools::toTitleCase(hemi_order), "hemisphere"))

  list(brain = brain, outline = outline, col_lab = col_lab, row_lab = row_lab,
       networks = sort(unique(na.omit(brain$network))))
}


plot_brain_yeo <- function(y, net.names, template = NULL,
                           title = NULL, legend_title = NULL,
                           scale = c("diverging", "sequential", "viridis"),
                           midpoint = 0, limits = NULL,
                           colours = NULL,
                           na_col = "grey90",
                           outline_col = "grey30", outline_lwd = 0.4,
                           label_size = 3.5, legend_rows = 3){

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
  # label_size   :  text size of the column (view) and row (hemisphere) titles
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
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.title.position = "top")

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
      theme(legend.key.width = unit(2, "cm"))
  } else {
    lev = if(is.factor(y)) levels(y) else unique(as.character(y))
    p = p +
      {if(is.null(colours))
        scale_fill_hue(breaks = lev, na.value = na_col, name = legend_title)
       else
        scale_fill_manual(values = colours, breaks = lev, na.value = na_col, name = legend_title)} +
      guides(fill = guide_legend(nrow = legend_rows, byrow = TRUE))
  }

  if(!is.null(title)) p = p + ggtitle(title)
  p
}

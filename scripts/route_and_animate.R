# Hot Creek 2017 storm pulse. Run from the root of this extracted project.
# install.packages(c("sf", "av")) # once, if needed.
library(sf)
if (!requireNamespace("av", quietly = TRUE)) stop("Install av with install.packages('av').")
stopifnot(file.exists("data/Hot_Creek_Routing_Network.gpkg"))
net <- st_read("data/Hot_Creek_Routing_Network.gpkg", "reaches", quiet=TRUE)
basin <- st_read("data/Hot_Creek_Routing_Network.gpkg", "watershed", quiet=TRUE)
outlet <- st_read("data/Hot_Creek_Routing_Network.gpkg", "routing_outlet", quiet=TRUE)
p <- read.csv("data/event_precipitation_hourly.csv")
q <- read.csv("data/event_discharge_15min.csv")
e <- read.csv("data/event_metrics.csv")[1,]
p$selected_storm <- tolower(as.character(p$selected_storm)) == "true"
n <- nrow(net)
t <- seq(0, 96, by=0.25)
velocity <- 2 # m/s, explicit sensitivity parameter
delay <- net$length_m / velocity / 3600
stopifnot(!anyDuplicated(net$from_node), n == 3326L)
terminal <- setdiff(net$to_node, net$from_node)
stopifnot(length(terminal) == 1L)
p$effective_precip_mm <- ifelse(p$selected_storm, p$precip_mm * e$runoff_ratio, 0)
src <- p$effective_precip_mm[match(floor(t + 1e-9), p$relative_hour)]
stopifnot(all(is.finite(src)), max(src) > 0)
shift <- function(y, dt) {
  z <- approx(t, y, xout=t-dt, rule=1, ties="ordered")$y
  z[is.na(z)] <- 0
  z
}
incoming <- split(seq_len(n), as.character(net$to_node))
get_in <- function(node) {
  x <- incoming[[as.character(node)]]
  if (is.null(x)) integer(0) else x
}
children <- match(net$to_node, net$from_node)
pending <- vapply(net$from_node, function(u) length(get_in(u)), integer(1))
queue <- which(pending == 0)
weighted <- matrix(0, nrow=n, ncol=length(t))
up_len <- numeric(n)
done <- 0L
# Local reach midpoint source and all upstream inputs routed to downstream reach end.
while (length(queue)) {
  i <- queue[1]; queue <- queue[-1]
  old <- get_in(net$from_node[i])
  weighted[i,] <- net$length_m[i] * shift(src, delay[i]/2)
  if(length(old)) weighted[i,] <- weighted[i,] + shift(colSums(weighted[old,,drop=FALSE]), delay[i])
  up_len[i] <- net$length_m[i] + sum(up_len[old])
  j <- children[i]
  if (!is.na(j)) {
    pending[j] <- pending[j] - 1L
    if(pending[j] == 0L) queue <- c(queue,j)
  }
  done <- done + 1L
}
stopifnot(done == n, all(up_len>0))
mean_intensity <- sweep(weighted, 1, up_len, "/")
relative <- mean_intensity / max(src)
relative[relative < 0] <- 0
relative[relative > 1] <- 1
outlet_i <- which(net$to_node == terminal)
dir.create("outputs",showWarnings=FALSE)
write.csv(data.frame(elapsed_h=t,outlet_effective_intensity_mm_h=mean_intensity[outlet_i,],
                     relative_outlet_pulse=relative[outlet_i,]),
          "outputs/routed_outlet_signal_R.csv", row.names=FALSE)
# R-rendered synchronized network, hourly precipitation, and 15-minute USGS hydrograph.
# Identical numerical routing; layout may differ slightly from the supplied draft video.
frames_dir <- file.path("outputs","r_frames")
dir.create(frames_dir, showWarnings=FALSE)
frame_i <- seq(1,length(t),by=2)
cols <- colorRampPalette(c("#9ed8dc","#34a4bb","#2069a7","#12355a"))(101)
clock <- as.POSIXct(e$plot_start,format="%Y-%m-%dT%H:%M:%OSZ",tz="UTC")
ticks <- c(0,7,31,55,79,96)
tick_labels <- c("Jan 1\n17:00","Jan 2\n00:00","Jan 3","Jan 4","Jan 5","Jan 5\n17:00")
for (k in seq_along(frame_i)) {
  j <- frame_i[k]; path <- file.path(frames_dir,sprintf("frame_%04d.png",k))
  png(path,width=1440,height=810,res=100)
  par(oma=c(4.0,0.5,4.0,0.5),bg="#f5f7f8")
  layout(matrix(c(1,2,1,3),2,2,byrow=TRUE),widths=c(1.1,1))
  par(mar=c(2,1,2,1))
  plot(st_geometry(basin),col="#eef1e9",border="#687d79",reset=FALSE,main="Synthetic stream network")
  val <- relative[,j]
  cc <- cols[1+pmin(100L,floor(100*val))]
  cc[val<1e-5] <- "#a4b5bc"
  plot(st_geometry(net),add=TRUE,col=cc,lwd=.35+(net$stream_order-1)*.22)
  plot(st_geometry(outlet),add=TRUE,col="#e07832",pch=19,cex=1.4)
  legend("bottomleft",legend=c("No pulse","Low","Moderate","High","Outlet"),
         col=c("#a4b5bc",cols[1],cols[51],cols[101],"#e07832"),lty=c(1,1,1,1,NA),
         pch=c(NA,NA,NA,NA,19),lwd=2,bty="n",cex=.85)
  par(mar=c(1,5,3,1))
  plot(NA,xlim=c(0,96),ylim=c(0,14),xlab="",ylab="Precipitation (mm/h)",xaxt="n",main="Hourly precipitation | NOAA")
  rect(p$relative_hour,0,pmin(96,p$relative_hour+.9),p$precip_mm,border=NA,
       col=ifelse(p$selected_storm,"#287aa9","#d18c46"))
  abline(v=t[j],col="#e07832",lwd=2)
  legend("topright",c("Selected storm","Other precipitation"),fill=c("#287aa9","#d18c46"),bty="n",cex=.8)
  par(mar=c(4,5,3,1))
  plot(q$relative_hour,q$q_cfs,type="l",col="#254d64",lwd=2,xlim=c(0,96),ylim=c(24,40),
       xaxt="n",xlab="Time (UTC)",ylab="Discharge (cfs)",main="Observed discharge | USGS 10265150")
  axis(1,at=ticks,labels=tick_labels,cex.axis=.78)
  abline(v=t[j],col="#e07832",lwd=2)
  points(84,e$peak_q_cfs,pch=19,col="#e07832")
  mtext("HOT CREEK | January 2, 2017 storm pulse",side=3,outer=TRUE,line=2.1,cex=1.45,font=2)
  mtext(paste(format(clock+t[j]*3600,"%b %d %Y %H:%M UTC",tz="UTC"),
              sprintf("| %s/%s reaches active | %.1f elapsed h",sum(val>=1e-5),n,t[j])),
        side=3,outer=TRUE,line=.6,cex=.95)
  mtext("93.8 mm selected storm | 0.0184% runoff ratio | 0.0172 mm effective depth | 2 m/s channel velocity",
        side=1,outer=TRUE,line=1.7,cex=.9)
  mtext("Modeled pulse: conceptual length-weighted intensity, not simulated discharge. Gray: inactive; width: Strahler order.",
        side=1,outer=TRUE,line=.5,cex=.8)
  dev.off()
}
av::av_encode_video(file.path(frames_dir,sprintf("frame_%04d.png",seq_along(frame_i))),
                    output="outputs/Hot_Creek_Storm_Pulse_R.mp4",framerate=8)
message("Created outputs/Hot_Creek_Storm_Pulse_R.mp4")

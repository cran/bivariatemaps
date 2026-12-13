#' tempbetagrid: Calculates Temporal Beta Grid Using Species' Occurrences
#' @export
#' @examples
#' # Make sure to load the packages:
#' #library(rgdal)
#' #library(picante)
#' #library(betapart)
#' #library(raster)
#'
#' # Now download the following zip file:
#' # http://www.mediafire.com/file/wkm4g459umc16be/tempbetagridfiles.zip
#'
#' # Load the species occurrences for the present time.
#' #These are the occurrences (not real, just as example) of some
#' #mammals of Cerrado in the present.
#' #present <- read.table(choose.files(), row.names=1, head=T)
#'
#' # Now load the species occurrences for the future.
#' #These are the occurrences of some mammals in the near future.
#' #future <- read.table(choose.files(), row.names=1, head=T)
#'
#' # And load the phylogeny of these species
#' #(if you want to calculate phylogenetic beta diversity):
#' #phylo <- read.tree(choose.files())
#'
#' # Call the function and get results!
#' #results <- tempbetagrid(oc1=present, oc2=future, index="sorensen")
#'
#' # If you want to calculate temporal phylogenetic beta diversity,
#' #you can add these other arguments:
#' #resultsphylo <- tempbetagrid(oc1=present, oc2=future, index="sorensen",
#' #phylobeta=T, phylotree=phylo)
#'
#' # If you want to plot a cool beta diversity map, you can do the following.
#' #  Load the grid (shapefile).
#' #This is a grid of 0.25 degree lat/long of Cerrado corresponding to the
#' #occurrence matrices used when calling the "tempbetagrid" function.
#' #grid<- readOGR(choose.files(), "cerrado")
#'
#' # Create new layer in grid file for the temporal beta diversity in each cell
#' #grid$beta <- results[,3]
#'
#' # Also, create a new layer in our grid file for the rate of
#' #"turnover/total beta diversity" in each cell.
#' #grid$turnbeta <- results[,4]
#'
#' # Now create a raster with the same extent and resolution as our
#' #original grid (in our example, 0.25 degree lat/long):
#' #emptyraster <- raster(extent(shape))
#' #res(emptyraster)=0.25
#'
#' # Assign values to the new raster according to the beta diversity layer
#' #in our original grid.
#' #rbeta <- rasterize(grid, field="beta", emptyraster)
#'
#' # Also, assign values to the new raster according to the rates of
#' #"turnover/beta diversity" layer in our original grid.
#' #rturnbeta <- rasterize(grid, field="turnbeta", emptyraster)
#'
#' # Make a cool color palette:
#' #my.colors = colorRampPalette(c("white","lightblue", "yellow","orangered", "red"))
#'
#' # Plot the map wth beta diversity values
#' #plot(rbeta, col=my.colors(255), frame.plot=F, axes=F, box=F,
#' #add=F, legend.width=0.8, legend.shrink=1)
#'
#' # And now the map with "turnover/beta diversity" values
#' #plot(rturnbeta, col=my.colors(255), frame.plot=F, axes=F,
#' #box=F, add=F, legend.width=0.8, legend.shrink=1)
#'
#' # Using these two maps we can see not only the distribution of
#' #beta diversity values, but also if these values are most represented by
#' #turnover or nestedness.
#'
#' # More info: https://rfunctions.blogspot.com/2016/10/calculating-temporal-beta-diversity-on.html
#' @description Uses two occurrence matrices (from different time periods) to calculate temporal beta diversity for each site or grid cell.
#' @return A data frame with values of turnover, nestedness, beta diversity, and turnover/beta for each site or grid cell.
#' @param oc1 Community data matrix (species occurrence on each grid cell).
#' @param oc2 Second community data matrix (species occurrence on each grid cell) for another time period.
#' @param phylotree Optional phylogenetic tree ("phylo" class). It can also be a functional dendrogram.
#' @param phylobeta Optional boolean indicating whether or not to calculate phylogenetic beta diversity (see "phylo.beta.pair" function in "betapart" package) instead of the usual beta diversity (see "beta.pair" function in "betapart" package). Default is F.
#' @param index Calculate "sorensen" or "jaccard". Default is "sorensen".
tempbetagrid<-function(oc1, oc2, index="sorensen", phylotree, phylobeta=F){
  tempturn<-numeric(nrow(oc1))
  tempnest<-numeric (nrow(oc1))
  tempbeta<-numeric(nrow(oc1))
  tempturnbeta<-numeric (nrow(oc1))
  for(i in 1:nrow(oc1) ){
    namesoc1<-names(oc1)[oc1[i,]==1]
    namesoc2<-names(oc2)[oc2[i,]==1]
    both<-namesoc1[namesoc1%in%namesoc2]
    bothmat<-rbind(rep(1,length(both)),rep(1,length(both)))
    colnames(bothmat)<-both
    namoc1<-namesoc1[namesoc1%in%namesoc2==FALSE]
    nam1mat<-rbind(rep(1,length(namoc1)),rep(0,length(namoc1)))
    colnames(nam1mat)<-namoc1
    namoc2<-namesoc2[namesoc2%in%namesoc1==FALSE]
    nam2mat<-rbind(rep(0,length(namoc2)),rep(1,length(namoc2)))
    colnames(nam2mat)<-namoc2
    matcomp<-cbind(bothmat,nam1mat,nam2mat)
    forprune<-t(data.frame(names(data.frame(matcomp))))
    colnames(forprune)<-forprune
    ifelse(phylobeta==T, betas<-betapart::phylo.beta.pair(matcomp, picante::prune.sample(forprune, phylotree), index.family=index), betas<-betapart::beta.pair(matcomp, index.family=index) )
    tempturn[i]<-betas[[1]]
    tempnest[i]<-betas[[2]]
    tempbeta[i]<-betas[[3]]
    tempturnbeta[i]<-betas[[1]]/betas[[3]]}
  return(data.frame(turnover=tempturn,nestedness=tempnest,beta=tempbeta,turn.beta=tempturnbeta))}

#' ancestree: Get a Phylogeny that Starts at the Common Ancestor of a Group of Species
#' @export
#' @examples
#' # First, download these two files:
#' # Download the 'source' phylogeny (all five species):
#' # http://www.mediafire.com/?px7a657ufgrblct
#' # Download '.csv' file (observe the three Tapirus spp in first row):
#' # https://www.mediafire.com/file/2a4cdz300iubm6e/samplesp.csv/file
#'
#' # Make sure to load these packages:
#' #library(ape)
#' #library(picante)
#'
#' #tree<-read.tree(choose.files()) # load tree
#' #tree<-as.phylo(tree) # transform into phylo class
#'
#' # load sample file (notice the 'head=T' argument-it will make the columns' names
#' #equal to species' names placed in the table's first row)
#' #sample<-read.csv(choose.files(),head=T,sep=";")
#'
#'
#' # Call the function:
#' #anctree<-ancestree(sample,tree)
#' #plot(anctree)
#'
#' # For more info:
#' # https://rfunctions.blogspot.com/2013/04/ancestree-function-get-phylogeny-that.html
#' @description Uses a sample of species to get the phylogeny that starts at the common ancestor of the sample.
#' @return A phylogeny that starts at the common ancestor of the provided sample.
#' @param sample A data frame with species in columns' names (check out example link).
#' @param tree .tre phylogenetic tree of species.
ancestree<-function(sample,tree){
  cnames<-colnames(sample)
  tree<-ape::as.phylo(tree)
  ca<-ape::mrca(tree)
  ca<-data.frame(ca)
  nameca<-ca[cnames,cnames]
  allanc<-unique(unlist(c(nameca[,1:length(nameca)])))
  unicnodes<-base::sort(allanc[allanc>length(tree$tip.label)])
  nnodefor<-numeric(length(unicnodes))
  nprunsizefor<-numeric(length(unicnodes))
  for(i in 1:length(unicnodes)){
    phy<-ape::extract.clade(tree,unicnodes[i])
    nnodefor[i]<-length(phy$tip.label)
    prunt<-picante::prune.sample(sample,phy)
    nprunsizefor[i]<-length(prunt$tip.label)
  }
  resul<-rbind(unicnodes,nprunsizefor,nnodefor)
  resul<-resul[,base::order(-resul[2,],resul[3,])]
  bestnode<-resul[1,1]
  bestphylo<-ape::extract.clade(tree,bestnode)
  return(bestphylo)
}

#' EcoEDGE: Ecologically and Evolutionarily Distinct and Globally Endangered
#' @export
#' @examples
#' #Make sure to load packages:
#' #library(ade4)
#' #library(clue)
#' #library(picante)
#' #library(caper)
#'
#' # Download file with threat categories and traits for mammals:
#' # https://www.mediafire.com/file/dh6p6obk7k8umfy/mammal.traits.and.cat.csv/file
#' # Now, download the phylo tree for these mammals:
#' # https://www.mediafire.com/file/xpwwaz22njrfyzu/fritzalldata.txt/file
#'
#' # Load traits file:
#' #traits <- read.csv(choose.files(), head=T, sep=";", row.names=1)
#'
#' # Binary traits:
#' #diet<-prep.binary(traits[,3:10], col.blocks = 8, label = "dieta")
#' #method<-prep.binary(traits[,11:15], col.blocks = 5, label = "method")
#' #activity<-prep.binary(traits[,16:19], col.blocks = 4, label = "activity")
#'
#' #Quantitative trait
#' #mass <- data.frame(traits[, 2])
#' #rownames(mass)<-rownames(traits)
#'
#' # Load the phylogeny:
#' #phylo<-read.tree(choose.files())
#'
#' # Create a functional dendrogram for mammal species:
#' #ktab1 <- ktab.list.df(list(mass,diet,method,activity))
#' #distrait <- dist.ktab(ktab1, c("Q", "B", "B", "B"), c("scaledBYrange"))
#' #tree=hclust(distrait,"average")
#' #functree<-as.phylo(tree)
#'
#' # Check if the cophenetic matrix of the functional dendrogram
#' #explains a lot of the original trait dist matrix.
#' #cor(as.dist(cophenetic(functree)),as.dist(distrait))
#'
#' # Now let us run the function:
#' #res<-EcoEDGE(traits,phylo,functree)
#'
#' # It will return a matrix with sp names, threat category, eco and evolutionary
#' #distinctiveness, EcoDGE, EDGE, and EcoEDGE scores.
#'
#' # Fine, now... do you remember that graph we saw before with evolutionary and
#' #ecological distinctiveness? Let us make it.
#'
#' # First, let us order the results to make the most endangered species be at
#' #the end of the matrix.
#' #X1<-res[res[,1]=="LC",]
#' #X2<-res[res[,1]=="NT",]
#' #X3<-res[res[,1]=="VU",]
#' #X4<-res[res[,1]=="EN",]
#' #X5<-res[res[,1]=="CR",]
#' #res<-rbind(X1,X2,X3,X4,X5)
#'
#' #plot(res[,3],res[,2],col=ifelse(res[,1]=="LC","green",ifelse(res[,1]=="NT",
#' #"yellow",ifelse(res[,1]=="VU","orange",ifelse(res[,1]=="EN","brown",
#' #ifelse(res[,1]=="CR","red","black"))))),frame.plot=0,
#' #xlab="Evolutionary Distinctiveness",ylab="Ecological Distinctiveness",
#' #pch=16,cex.lab=1.5,cex.axis=1.4,xlim=c(0,max(res[,3])),ylim=c(0,max(res[,2])))
#'
#' #xx=quantile(res[,3])[4]
#' #yy=quantile(res[,2])[4]
#' #abline(h=xx,v=yy,lty=5)
#'
#' # We can see if endangered species are eco and/or evolutionarily distinct
#' #(LC=green, NT=yellow, VU=orange, EN=brown, CR=red).
#' # The lines are in the 75% quartiles of X and Y axes.
#'
#' # For more about the function:
#' #https://rfunctions.blogspot.com/2021/03/ecoedge-ecologically-and-evolutionarily.html
#' @description Calculates ED, EcoD, EDGE, EcoDGE, and EcoEDGE, from Red List Categories, a phylogenetic tree, and a functional dendrogram.
#' @return A table with calculated values for each variable.
#' @param category data frame where the first column contains the red list categories of species.
#' @param phylo phylogenetic tree of species.
#' @param func functional dendrogram of species.
#' @param funcweight weight of ecological distinctiveness on the calculation of EcoEDGE scores.
#' @param phyloweight weight of evolutionary distinctiveness on the calculation of EcoEDGE scores. Sum of funcweight and phyloweight must be equal to 1.
#' @param polytomy how to handle polytomies in the phylogeny and the functional dendrogram. See "ed.calc" function for details.
EcoEDGE<-function(category,phylo,func,funcweight=0.5,phyloweight=0.5,polytomy="isaac"){
  maxphy<-max(phylo$edge.length)
  maxfun<-max(func$edge.length)
  ratio<-maxphy/maxfun
  funccor<-func
  funccor$edge.length<-func$edge.length*ratio
  cat<-data.frame(category[,1])
  rownames(cat)<-rownames(data.frame(category))
  catpre<-cat
  cat<-ifelse(cat=="LC",0,ifelse(cat=="NT",1,ifelse(cat=="VU",2,ifelse(cat=="EN",3,ifelse(cat=="CR",4,NA)))))
  mammcm<-caper::clade.matrix(phylo)
  mamm.ed<-caper::ed.calc(mammcm, polytomy.cf=c(polytomy))
  phyloED<-mamm.ed[[1]]
  rownames(phyloED)<-phyloED[,1]
  mammcmfd<-caper::clade.matrix(funccor)
  mamm.ecod<-caper::ed.calc(mammcmfd, polytomy.cf=c(polytomy))
  funcED<-mamm.ecod[[1]]
  rownames(funcED)<-funcED[,1]
  EEDGE<-data.frame(matrix(0, length(cat[,1]),6))

  for(i in 1:length(category[,1])){
    rname<-rownames(cat)[i]
    rownames(EEDGE)[i]<-rname
    categorycat<-as.character(catpre[rname,1])
    categoryval<-cat[rname,1]
    fun<-funcED[rname,2]
    phy<-phyloED[rname,2]
    EcoD<-log(1+fun)+((categoryval)*log(2))
    EDGE<-log(1+phy)+((categoryval)*log(2))
    EEDGEsp<-log(1+((fun*funcweight)+(phy*phyloweight)))+((categoryval)*log(2))
    EEDGE[i,1]<-categorycat
    EEDGE[i,2]<-fun
    EEDGE[i,3]<-phy
    EEDGE[i,4]<-EcoD
    EEDGE[i,5]<-EDGE
    EEDGE[i,6]<-EEDGEsp
  }
  colnames(EEDGE)<-c("Threatened Category","EcoD","ED","EcoDGE","EDGE","EcoEDGE")
  return(EEDGE)
}

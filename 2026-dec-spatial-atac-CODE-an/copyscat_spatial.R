#COPYSCAT SPATIAL FUNCTIONS
library(ggplot2)
library(scales)
library(CopyscAT)
library(mixtools)
normalizeMatrixN <- function(inputMatrix,logNorm=FALSE,maxZero=2000,imputeZeros=FALSE,blacklistProp=0.8, priorCount=1,blacklistCutoff=100,dividingFactor=1e6,upperFilterQuantile=0.95,cpmNorm=T,spatialCoord=NULL)
{
  sc_t<-data.table(t(inputMatrix))
  if (!is.null(spatialCoord))
  {
    print("filter with spatial coordinates")
    spatialCoord2 = spatialCoord %>% filter(blank==1)
    spatialCoord2$barcode = sprintf("%s-1",spatialCoord2$barcode)
    sc_t<-data.table(t(scData[which(rownames(scData) %in% spatialCoord2$barcode),]))
    print(ncol(sc_t))
  }
  cellReads<-data.table::transpose(sc_t[,lapply(.SD,sum)],keep.names="Cell")
  pdf(str_c(scCNVCaller$locPrefix,scCNVCaller$outPrefix,"_signal_distribution.pdf"),width=6,height=4)
  hist(cellReads$V1, breaks=50,main=scCNVCaller$outPrefix,xlab = "Signal")
  abline(v=quantile(cellReads$V1,upperFilterQuantile),col=c("red"),lty=2)
  dev.off()
  
  readsCells=cellReads[,mean(V1)]
  #apply quantile filter
  sc_t[,cellReads[cellReads[,V1>quantile(cellReads$V1,upperFilterQuantile)]]$Cell:=NULL]
  nCells<-nrow(cellReads)
  print(str_c("Total number of starting cells: ",nCells," Average reads per cell: ",mean(readsCells)))
  scCNVCaller$meanReadsPerCell<-readsCells
  blacklistPropCutoff=blacklistProp*nCells
  #good
  #find bad columns
  sc_lines<-data.table(inputMatrix)
  # head(sc_lines)
  #blacklistCutoff = 500
  sc_lines<-sc_lines[,lapply(.SD,function(x) x<blacklistCutoff)][,lapply(.SD,sum)]
  sc_pos<-data.table::transpose(sc_lines,keep.names = "Pos")
  blacklistRegions<-sc_pos[which(sc_pos[,V1>=blacklistPropCutoff]),]$Pos
  print(sprintf("Blaclist regions: %d",length(blacklistRegions)))
  print(sprintf("Total bins: %d",nrow(sc_pos)))
  if (length(blacklistRegions)==nrow(sc_pos))
  {
    print("Error: no regions meet cutoff criteria")
    return(NULL)
  }
  sc_t2<-sc_t[which(sc_pos[,V1<blacklistPropCutoff]),lapply(.SD,function(x) as.numeric(x<blacklistCutoff))][,lapply(.SD,sum)]
  print(sc_t[which(sc_pos[,V1<blacklistPropCutoff]),lapply(.SD,function(x) as.numeric(x<blacklistCutoff))][1:10,1:10])
  #print(sc_t2[,1:100])
  
  sc_zeros<-data.table::transpose(sc_t2,keep.names="Cells")
  #print(sc_zeros)
  #zero_cutoff=zero_cutoff
  zero_list<-sc_zeros[which(sc_zeros[,V1<maxZero])]$Cells
  zero_list
  #print(zero_list)
  #zeros<-rownames_to_column(tmp1,var="Chrom") %>% dplyr::filter(!(Chrom %in% blacklistRegions$Chrom)) %>% summarise_if(is.numeric,funs(sum(.==0))) %>% gather(Cell,Value) %>% mutate(cellPass=(Value<maxZero))
  scCNVCaller$cellsPassingFilter<-length(zero_list)
  print(str_c(scCNVCaller$cellsPassingFilter, " cells passing filter"))
  #get low confidence regions
  #message(blacklistRegions$Chrom)
  #hist(zeros$Value,breaks=100)
  #zeros$Cell[zeros$cellPass==TRUE]
  tmp1 <- as.data.frame(sc_t,stringsAsFactors=FALSE) %>% dplyr::select(zero_list)
  raw_medians<-t(data.table::transpose(sc_t[,..zero_list])[,lapply(.SD,median)])
  #tmp1
  tmp1<-cbind.data.frame(tmp1,raw_medians=raw_medians,stringsAsFactors=FALSE)
  #impute zeros in cells passing filter
  if (imputeZeros==TRUE)
  {
    tmp3 <- tmp1 %>% mutate_at(vars(ends_with(scCNVCaller$cellSuffix)),~ if_else(. == 0,raw_medians,.)) # %>% dplyr::select(-raw_medians)
  }
  else
  {
    tmp3 <- tmp1  # %>% dplyr::select(-raw_medians)
  }
  #now normalize quantiles to account for differences in coverage
  #scData_n<- normalize.quantiles(scData_t)
  scData_n<-tmp3
  if (cpmNorm==TRUE)
  {
    scData_n<-cpm(tmp3,log = logNorm,prior.count = priorCount)
  }
  
  rownames(scData_n)<-colnames(inputMatrix)
  colnames(scData_n)<-colnames(tmp3)
  #scData_n
  head(scData_n)
  #var_int<-apply(scData_n[1:nrow(scData_n),], 1, var, na.rm=TRUE)
  #scData_nv<-cbind(scData_n,nvariance=var_int)
  scData_nc_split <- rownames_to_column(as.data.frame(scData_n),var = "Loc") %>% mutate(blacklist=(Loc %in% blacklistRegions)) %>% separate(col=Loc,into=c("chrom","pos"))
  scData_k<- scData_nc_split %>% mutate_at(vars(ends_with(scCNVCaller$cellSuffix)),list(~ (./ dividingFactor)))
  return(scData_k)
}
summariseSpatialData <- function(inputMatrix,cnvFactor = 0.7, makeHeatmap=T,makeLogRatioPlot=T,rawMatrix,meanThreshold=0.3,cpgThreshold=300,middleBound=0.45,expandLevel=1.3,pseudocount=250, madThreshold=0.66,madConstant=1,shrinkageFactor=0.1)
{
  #fragCoverage = rowSums(rawMatrix)
  #scData_collapse$medianNorm
  scData_k <- inputMatrix %>% mutate(chromArm=scCNVCaller$cytoband_data$V4,cpg=scCNVCaller$cpg_data$cpg_density) %>% mutate(chrom=str_c(chrom,chromArm)) %>% dplyr::filter(cpg>cpgThreshold)
  #remove centromeric framgents
  # %>% dplyr::filter(cpg!=0)
  #gender determination
  #sckn<-data.table(scData_k)
  #total_cpg<-sckn[,summaryFunction(cpg),by="chrom"]
  #TODO: above isn't used - filter?
  #segment list
  segs_v = column_to_rownames(scData_k %>% mutate(loc=str_c(chrom,pos,sep="_")) %>% dplyr::filter(blacklist==FALSE) %>% dplyr::select(-chrom,-pos,-raw_medians,-blacklist,-chromArm),
                              var="loc")
  #add a pseudocount
  #
  segs_v2 = segs_v %>% mutate(across(ends_with("-1"),function(x){return(x+pseudocount)}))
  #1+tssEnrich*cpg^powVal)
  #0.73
  #TODO: reparametrize this part
  #seq(0,1,by=0.05)
  
  #0.7 to 0.8 is optimal
  #changed from 1 + thing
  #this isn't really needed
  #segs_v2 = segs_v %>% mutate(across(ends_with("-1"),function(x){return(x/(cpg^cnvFactor))}))
  
  chromList=data.frame(chrom=str_match(rownames(segs_v2),"chr[0-9XY]+"))
  rownames(chromList) = rownames(segs_v2)
  #print(chromList)
  #TODO compare frag coverage w clusters to see if it correlates
  segs_v3 = rownames_to_column(segs_v2,var="loc") %>% separate_wider_delim(loc,names=c("chrom","pos"),delim="_") %>% dplyr::filter(!str_detect(chrom,"cen")) %>% dplyr::filter(!str_detect(chrom,"chr2[12]p")) %>% dplyr::filter(!str_detect(chrom,"chrY"))
  #compute means i.e. depth normalize each cell
  #cell_medians = apply(segs_v3 %>% dplyr::select(ends_with("-1")),2,median)
  cell_sums = apply(segs_v3 %>% dplyr::select(ends_with("-1")),2,sum)
  #corrections for low-efficiency / low-coverage samples
  print(median(cell_sums))
  if (median(cell_sums)<5e6)
  {
    pseudocount = 200
    madThreshold = 0.8
  }
  print(head(cell_sums))
  #print(median(cell_medians))
  #print(head(cell_medians))
  #print(head(cell_medians/median(cell_medians)))
  #TODO: can we normalize for segmental means or just swap when we do the normalization
  segs_v3_normed = bind_cols(segs_v3 %>% dplyr::select(chrom,pos,cpg),sweep(segs_v3 %>% dplyr::select(ends_with("-1")),2,cell_sums,"/")) #cell_medians/median(cell_medians),"/"))
  #print(apply(segs_v3_normed %>% dplyr::select(ends_with("-1")),2,median))
  #print(apply(segs_v3 %>% dplyr::select(ends_with("-1")),2,median))
  means = segs_v3_normed %>% group_by(chrom) %>% summarise_if(is.numeric,list(cutAverage))
  #print(head(means))
  #adjust means
  #means
  #means = means %>% dplyr::filter(!str_detect(chrom,"cen")) %>% dplyr::filter(!str_detect(chrom,"Y"))
  #pheatmap(t(column_to_rownames(means, var="chrom") ),cluster_rows = T,cluster_cols=F,clustering_method="ward.D",show_rownames = F,show_colnames = T,scale="row")
  #BiocManager::install("DNAcopy")
  
  #normalize
  mean_of_means = rownames_to_column(data.frame(mean=apply(column_to_rownames(means,var="chrom") %>% dplyr::select(-cpg),1,cutAverage)),var="chrom")
  #mean_sd = sd(mean_of_means$mean)
  #print(mean_sd)
  
  #mean_sd = apply(mean_of_means,)
  #question: is this the most appropriate mean
  mean_of_means = mean_of_means %>% mutate(mean=quantile(mean,probs=meanThreshold))
  #print(mean_of_means)
  #compute Sd of means and adjust accordingly
  
  #print(mean_sd)
  with_means = left_join(segs_v3_normed,
                         mean_of_means,
                         by="chrom")
  #normalize by means
  #sweep(test123$normalizedSegs %>% dplyr::select(ends_with("-1")),
  #      1,
  #      test123$normalizedSegs$mean,
  #      "/"
  #      )
  with_means = with_means %>% mutate(across(ends_with("-1"),function(x){return(x/mean)}))
  #this is where we should calc SD and renormalize baseline
  #%>% group_by(chrom)
  #chrom_sds = apply(t(column_to_rownames(with_means  %>% summarise_if(is.numeric,list(mean)),
  #                   var="chrom") %>% dplyr::select(-cpg,-mean)),2,sd)
  #chrom_sds = apply(with_means  %>% dplyr::select(-cpg,-mean,-chrom,-pos),1,sd)
  #JUL 2025: replace or add above with chrom MADs to better tolerate zeros
  
  chrom_mad = apply(segs_v3_normed  %>% dplyr::select(-cpg,-chrom,-pos),1,mad,constant=madConstant)
  print(chrom_mad)
  chrom_mad = pmin(chrom_mad,unlist(quantile(chrom_mad,madThreshold))) #don't overcorrect the most variable pieces
  #print(chrom_sds)
  #NORMALIZE TO MAD
  with_means = cbind(with_means  %>% dplyr::select(cpg,mean,chrom,pos),
        sweep(with_means  %>% dplyr::select(-cpg,-mean,-chrom,-pos),1,chrom_mad,FUN="/"))
  #print(contractFactor)
  #print(head(with_means))
  
  #TODO: add scaling to adapt to baseline
  #normalize
  #t1_seq = data.frame(seq=rowMeans(t1))
  #cutAverage works best to limit outliers -- examine the optimal
  #option - can see replacing trimmed mean with a Winsorized mean
  t1_seq = data.frame(seq=apply(with_means %>% dplyr::select(-chrom,-pos,-cpg,-mean),1,cutAverage))
  print(head(t1_seq))
  t1_seq = t1_seq %>% mutate(ident=row_number(),chrom=with_means$chrom,loc=with_means$pos)
  chrom_ids = str_match(t1_seq$chrom,"chr[0-9XY]+")
  t1_seq = t1_seq %>% mutate(chrom2=factor(chrom_ids,levels=unique(chrom_ids))) %>% mutate(chrom2=as.numeric(chrom2) %% 2) %>% dplyr::filter(!str_detect(chrom,"cen")) %>% mutate(chrom2=factor(chrom2))
  #want log median(t1_seq$seq) to be 1
  #center these
  print(quantile(t1_seq$seq,middleBound))
  meanQuantile = unlist(quantile(t1_seq$seq,middleBound))
  #add expansion factor
  t1_seq$seq = t1_seq$seq/meanQuantile + 0.01
  print(head(t1_seq$seq ))
  print(sprintf("sd is %g",sd(log(t1_seq$seq,base=2))))
  logRatVals = log(t1_seq$seq,base=2)
  quant15 = unlist(quantile(logRatVals,probs=0.25))
  quant85 = unlist(quantile(logRatVals,probs=0.75))
  iqrvals = shrinkageFactor #fixed fudge factor quant85-quant15
  trimsd = sd(logRatVals) #[(logRatVals > quant15) & (logRatVals < quant85)])
  
  varLog =  3 * pmin(trimsd,0.25) / iqrvals # hard cutoff of 0.3 max SD to avoid excess effect of amps
  if (makeLogRatioPlot)
  {
    pdf(sprintf("%s%s_pdf_test_cnv_%g.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix,cnvFactor))
    print(ggplot(t1_seq %>% mutate(seq=log(seq,base=2)*varLog),aes(ident,seq,color=chrom2)) + geom_point() + geom_abline(slope=0,intercept=log(quantile(t1_seq$seq,middleBound),base=2)) + scale_color_grey() + theme_classic() +
            ylab("log ratio") + xlab("segment") + theme(legend.position = "none"))
    dev.off()
  }
  tmp_matrix = with_means %>% group_by(chrom) %>% summarise_if(is.numeric,cutAverage) # %>% summarise(dplyr::across(ends_with("-1"),list(transformLogratio)))
  tmp_matrix = column_to_rownames(tmp_matrix,var="chrom")
  chrom_count_matrix = t(tmp_matrix %>% dplyr::select(-cpg,-mean))
  print(meanQuantile)
  print(head(chrom_count_matrix))
  print(head(chrom_count_matrix/meanQuantile))
  chrom_count_temp = log(chrom_count_matrix/meanQuantile+0.01,base=2)
  #adjust to each cell has median zero
  tempMedians = rowMedians(chrom_count_temp)
  print(head(tempMedians))
  print(head(chrom_count_temp))
  chrom_count_temp = sweep(chrom_count_temp,1,tempMedians,'-') #center data
  print(head(chrom_count_temp))
  chrom_count_matrix = 2*2^(chrom_count_temp*varLog)
  return(list(perCell=with_means %>% dplyr::select(-chrom,-pos),perSegment=t1_seq,segmentMeans=means,normalizedSegs = with_means,chromMatrix=chrom_count_matrix,temp1=t1_seq,temp2=tmp_matrix))
}

assessNmfClusters <- function(inputMatrix,spatial_coord,nmfRank=3,spatialPlot=T)
{
  library(NMF)
  library(pheatmap)
  groupingField = "chrom"
  by_chrom = inputMatrix 
  if (!("chrom" %in% colnames(inputMatrix)))
  {
    groupingField = "seg_ident"
    by_chrom = inputMatrix %>% dplyr::select(-seg_id) %>% group_by(.data[[groupingField]]) %>% summarise_if(is.numeric,cutAverage)
  }
  else
  {
    by_chrom = inputMatrix %>% dplyr::select(-pos) %>% group_by(.data[[groupingField]]) %>% summarise_if(is.numeric,cutAverage)
  }
  print(groupingField)
  #by_chrom = inputMatrix %>% dplyr::select(-pos) %>% group_by(.data[[groupingField]]) %>% summarise_if(is.numeric,mean)
  by_chrom = column_to_rownames(by_chrom,var=groupingField) %>% dplyr::select(-cpg,-mean)
  print(by_chrom)
  nmf_stat_chrom = nmf(by_chrom,rank=nmfRank,method="Brunet")
  #"SVD factors contains both positive and negative weighted entries while NMF factors are strictly positive. 
  tmp_w = nmf_stat_chrom@fit@W
  #print(tmp_w)
  #print(str(tmp_w))
  #rownames(tmp_w) = unique(inputMatrix[groupingField])
  pdf(sprintf("%s%s_nmf_%s_cluster_cnv.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix,groupingField),width=6,height=8)
  print(pheatmap(tmp_w,cluster_rows = F,show_colnames = F,cluster_cols=F))
  dev.off()
  #pheatmap(nmf_stat_chrom@fit@H,scale="column",cluster_rows = F,show_colnames = F)
  cluster_assigns = apply(nmf_stat_chrom@fit@H,2,which.max)
  write.table(file=sprintf("%s%s_nmf_clusters_%s.tsv",scCNVCaller$locPrefix,scCNVCaller$outPrefix,groupingField),x=data.frame(nmf_seg_cluster=cluster_assigns),row.names=T,col.names=T,quote=F,sep="\t")
  
  names(cluster_assigns) = colnames(by_chrom)
  svd_clustered = bind_cols(data.frame(t(by_chrom)),data.frame(cluster=cluster_assigns))
  clustered_for_plot = svd_clustered %>% pivot_longer(cols=starts_with('chr'),names_to='chrom',values_to='val')
  clustered_for_plot = clustered_for_plot %>% mutate(chrom=factor(chrom,levels=unique(clustered_for_plot$chrom)))
  #TODO: tweak below to copy number stat DONE
  per_cluster_copynumber = clustered_for_plot %>% group_by(cluster,chrom) %>% summarise(avg=mean(val)) %>% mutate(avg=2*2^(log(avg))) %>% pivot_wider(names_from=cluster,values_from=avg)
  #View(clustered_for_plot %>% group_by(cluster,chrom) %>% summarise(avg=mean(val)) %>% mutate(avg=2*2^(log(avg))) %>% pivot_wider(names_from=cluster,values_from=avg))
  
  #HERE NMF 3 tends towards more "normal" cells but that seems strange / unusual
  #seems case with two distinct cases
  pdf(sprintf("%s%s_nmf_cluster_copy_%s_summary.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix,groupingField),width=10,height=8)
  print(ggplot(clustered_for_plot %>% mutate(cluster=factor(cluster)),aes(cluster,val,fill=cluster)) + geom_violin(scale="width") + scale_y_continuous(limits=c(0,6)) + facet_wrap(~chrom))
  print(ggplot(clustered_for_plot %>% mutate(cluster=factor(cluster)),aes(chrom,val,fill=cluster)) + geom_violin(scale="width")  + scale_y_continuous(limits=c(0,6))  + facet_wrap(~cluster,ncol=1) + theme(axis.text.x = element_text(vjust=0.5,hjust=1,angle=90)))
  dev.off()
  if (spatialPlot)
  {
    spatialCoord = spatial_coord
    spatialCoord$barcode = str_c(spatialCoord$barcode,"-1")
    #filter blanks
    spatialCoord = spatialCoord %>% dplyr::filter(blank==1)
    spatial_for_plot = inner_join(spatialCoord,rownames_to_column(svd_clustered,var="barcode"))
    
    pdf(sprintf("%s%s_nmf_%s_cluster_copy_spatial.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix,groupingField),width=10,height=8)
    #TODO: check orientation
    print(ggplot(spatial_for_plot %>% mutate(cluster=factor(cluster)),aes(x=x,y=y,color=cluster)) + geom_point() + scale_color_viridis_d(option='B',end=0.8) + scale_y_continuous(expand=c(1e-2,1e-2)) + scale_x_continuous(expand=c(1e-2,1e-2) + scale_y_reverse()) + theme_classic()) # + scale_color_brewer(type="qual",palette="Dark2") + theme_classic())
    dev.off()
  }
  return(list(clusterNmf=cluster_assigns,clusterCNV=per_cluster_copynumber))
}

#ADAPT FOR NEW VERSION
identifyCnvSegments <- function(inputMatrix)
{
  library(changepoint)
  chromSubsets = unique(inputMatrix$perSegment$chrom)
  chromLists = list()
  chromSets = data.frame()
  for (chromID in chromSubsets)
  {
    signalSubset = inputMatrix$perSegment %>% dplyr::filter(chrom == chromID)
    if (nrow(signalSubset) > 3)
    {
      cpts = cpt.meanvar(log(signalSubset$seq,base=2),penalty = "MBIC", method="PELT",minseglen = 2)
      #repurpose code to make lists flat for CN segments
      cpt_meanvars = data.frame(cpts@param.est,cpt=cpts@cpts) %>% mutate(cpt_start = lag(cpt)) %>% mutate(cpt_start = if_else(is.na(cpt_start),1,cpt_start))
      cpt_meanvars = cpt_meanvars %>% mutate(loc_end = signalSubset$loc[cpt_meanvars$cpt],loc_start = signalSubset$loc[cpt_meanvars$cpt_start],ident_end = signalSubset$ident[cpt_meanvars$cpt], ident_start = signalSubset$ident[cpt_meanvars$cpt_start])
      cpt_meanvars = cpt_meanvars %>% mutate(mean = 2*2^mean)
      chromLists[[chromID]] = list(signal=signalSubset,cpts=cpts,meanvars = cpt_meanvars)
      chromSets = bind_rows(chromSets,cpt_meanvars %>% mutate(chrom=chromID))
    }
  }
  chromSets = chromSets %>% mutate(segment_id = row_number())
  
  #TODO: compute variance for each segment
  #print(chromSets)
  chromSets = chromSets %>% mutate(segmentName=str_c(chrom,loc_start,loc_end,sep="_")) %>% mutate(segids = str_c(ident_start,ident_end,sep=","))
  intervals = seq(min(chromSets$ident_start),max(chromSets$ident_end))
  seg_idents = data.frame(seg_id = intervals,seg_ident = cut(intervals,c(chromSets$ident_start,max(chromSets$ident_end)),labels=chromSets$segmentName,include.lowest=T))
  segment_list = inner_join(inputMatrix$normalizedSegs %>% mutate(seg_id = row_number()),seg_idents,by=c("seg_id"))
  segment_list_means = segment_list %>% group_by(seg_ident) %>% dplyr::select(-chrom,-pos) %>% summarise_if(is.numeric,list(mean))
  #segment list medians
  #median_list = apply(segment_list_means %>% dplyr::select(-mean,-cpg,-seg_ident,-seg_id),1,median)
  #print(head(median_list))
  meanQuantile = unlist(quantile(apply(as.matrix(inputMatrix$normalizedSegs %>% dplyr::select(-cpg,-mean,-chrom,-pos)),1,cutAverage),0.50))
  #list_mads = apply(segment_list_means %>% dplyr::select(-mean,-cpg,-seg_ident,-seg_id),1,mad)
  #madQuantile = unlist(quantile(list_mads,0.25))
  #list_mads = pmax(list_mads,madQuantile)
  #print(list_mads)
  seglist_temp = sweep(segment_list_means %>% dplyr::select(-mean,-cpg,-seg_ident,-seg_id),1,meanQuantile,'/')
  #print(head(seglist_temp[1:10,1:10]))
  #seglist_temp = sweep(seglist_temp,1,1+list_mads,'/')
  #print(head(seglist_temp[1:10,1:10]))
  segment_list_means = cbind(segment_list_means %>% dplyr::select(seg_ident,cpg,mean,seg_id),seglist_temp)
  print(head(segment_list_means))
  #normalize to zero
  #mad for all
  transformLogratio = function(x){return(2*2^log(x,base=2))}
  segment_list_logratios = apply(column_to_rownames(segment_list_means %>% dplyr::select(-cpg,-mean,-seg_id),var="seg_ident"),1,transformLogratio)
  write.table(file=sprintf("%s%s_segment_list_by_logratio.tsv",scCNVCaller$locPrefix,scCNVCaller$outPrefix),x=segment_list_logratios,sep="\t",row.names=T,col.names=T,quote=F)
  return(list(segmentListMean=segment_list_means,segmentListCopyNumber=segment_list_logratios,segmentList=chromSets))
}


#todo: adapt with median vars (Jul 19)
#also consider redesigning this function
estimateSpotCopyNumberV2 <- function(normalizedSegments,spatialCoord,segmentChoice="chr7q",quantileProb=0.5,numSpots = 500,numComponents=3,estimatedCellularity=0.80,nIter=5000,quantEstimate=0.94)
{
  library(mixtools)
  #todo: estimate max n.components
  #median # of components <- median(rawSums)
 
  #so far so good
  #this approach works for high cellularity samples
  #0.3 is ok for high cellularity, closer to 0.5 for normcore or 0.4
  mean_v = median(apply(normalizedSegments,1,quantile,quantileProb))
  print(mean_v)

  #?quantile
  sd_v = median(apply(normalizedSegments,1,sd))
  lambdaParams = c(estimatedCellularity,(1-estimatedCellularity)*rep(1,numComponents-1)/(numComponents-1))
  normalized_vals = rgamma(shape=(mean_v/sd_v)^2,rate=(mean_v/(sd_v)^2),n=numSpots) ## rnorm(numSpots,mean=mean_v,sd=median(sds)/4) #/sqrt(nrow(mean_of_means)-1)) #/nrow(mean_of_means))
  cn_quantiles <- quantile(normalizedSegments[,segmentChoice], probs = seq(0.1, 0.9, length.out = numComponents))
  observed_cn = normalizedSegments[,segmentChoice]
  expectedMax = round(unlist(quantile(observed_cn,quantEstimate)))
  if (estimatedCellularity>0.7)
  {
    expectedMax = unlist(quantile(observed_cn,0.65))
    quantileProb = quantileProb - 0.1
  }
  print(expectedMax)
  print(cn_quantiles)
  #add some spike in abnormals
  normalized_vals_pos = rgamma(shape=(expectedMax/sd_v)^2,rate=(expectedMax/(sd_v)^2),n=numSpots/2) ## rnorm(numSpots,mean=mean_v,sd=median(sds)/4) #/sqrt(nrow(mean_of_means)-1)) #/nrow(mean_of_means))
  
  shape=rep(0,numComponents)
  rate=rep(0,numComponents)
  for(k in 1:numComponents) {
    # Use method of moments around each quantile
    subset_data <- observed_cn[abs(observed_cn - cn_quantiles[k]) < sd(observed_cn)]
    if(length(subset_data) > 1) {
      mean_k <- mean(subset_data)
      var_k <- var(subset_data)
      shape[k] <- mean_k^2 / var_k
      rate[k] <- mean_k / var_k
    } else {
      shape[k] <- cn_quantiles[k]^2 / var(observed_cn)
      rate[k] <- cn_quantiles[k] / var(observed_cn)
    }
  }
  print(shape)
  print(rate)
  #str_c(with_means$chrom,with_means$pos,sep="_")
  #TWO OR 3 COMPS
  n.components<-numComponents
  #lambda params
  print(lambdaParams)
  fit<-gammamixEM(c(normalized_vals,normalized_vals_pos,normalizedSegments[,segmentChoice]),
                  alpha=shape,
                  beta=rate,
                  lambda=lambdaParams,maxit = nIter,maxrestarts=50) #verb=TRUE,
  print(fit$lambda)
  params_1<-data.frame(t(fit$gamma.pars)) %>% mutate(mean=alpha*beta,sd=sqrt(alpha*(beta^2)),lambda=fit$lambda)
  params_1<-params_1 %>% arrange(lambda)
  print(params_1)
  #params_1 = slice_tail(params_1,n=2)
  if (estimatedCellularity>0.85)
  {
    #normal may be a low probability component
    params_1 = bind_rows(slice_head(params_1,n=1),slice_tail(params_1,n=1))
  }
  else
  {
    params_1 = slice_tail(params_1,n=2)
  }
  #check deltas 
  print(params_1)
  #compute probabilities for each value in the model and choose best component
  
  #PLOT V2 FROM INTERNET
  #https://stackoverflow.com/questions/38831436/graphical-output-of-density-for-the-function-gammamixem-package-mixtools
  mix.object <- fit
  
  k    <- ncol(mix.object$posterior)
  x    <- sort(mix.object$x)
  a    <- hist(x, plot = T)
  maxy <- 1.8*max(a$density) #,mix.object$lambda/mix.object$sigma) may need to adapt this fro Gamma
  
  main2 <- "Density Curves"
  xlab2 <- "Data" 
  col2  <- 2:(k+1) 
  
  
  #dev.off()
  pdf(sprintf("~/temp_data%s_%s.pdf",scCNVCaller$outPrefix,segmentChoice),width=5,height=3.5)
  hist(x, prob = TRUE, main = main2, xlab = xlab2, 
       ylim = c(0,maxy),breaks=50)
  for (i in 1:k) {
    print(lines(x, mix.object$lambda[i] * 
                  dgamma(x,shape=mix.object$gamma.pars[1,i],scale=mix.object$gamma.pars[2,i])))
  }
  dev.off()
  #ABOVE WORKS BUT WE NEED SOMETHING ELSE
  
  ##WHAT ABOUT ACTUAL SPECTRAL UNMIXING THINGS -- can we estimate based on ratios
  max(params_1$mean)
  estimatedCN = max(params_1$mean)  #1.5*params_1$mean[2]
  mean_for_calc = min(params_1$mean) #dodgy - favour median because this can be wonky but mean might ultimately be better
  #TODO: adapt for chromosome losses
  if ((estimatedCN - mean_for_calc) < 0.6)
  {
    ##if (estimatedCellularity<0.7)
    #{
    estimatedCN = expectedMax #unlist(quantile(observed_cn,quantEstimate))
    #}
  }
  print(estimatedCN)
  print(mean_for_calc)
  #flip if negative
  cellularityEstimate = abs(pmin(1,pmax(0,(normalizedSegments[,segmentChoice] - mean_for_calc)/(estimatedCN - mean_for_calc))))
  #mean estimate is 70% purity for 4218 -- this seems more appropriate
  #TODO: test for a loss
  
  #is subtracting two from a gain better
  spatial_coord<-spatialCoord %>% mutate(barcode=sprintf("%s-1",barcode))
  to_merge = data.frame(cellularity=cellularityEstimate,barcode=rownames(normalizedSegments))
  print(head(to_merge))
  #spatial_coord %>% mutate(barcode=sprintf("%s-1",barcode))
  spatial_cellularity = left_join(spatial_coord,
                                  to_merge,by="barcode")
  spatial_cellularity = spatial_cellularity %>% dplyr::filter(blank==1)
  
  #ggplot(spatial_cellularity,aes(x,y,color=cellularity)) + geom_point() + scale_color_viridis_c(begin=0,end=1,limits=c(0,1),option="A")
  pdf(sprintf("%s%s_cellularity_and_mean_%s_vals_%g_est.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix,segmentChoice,estimatedCellularity),width=5,height=4.5)
  print(ggplot(spatial_cellularity,aes(x,y,color=cellularity)) + geom_point() + scale_color_viridis_c(begin=0,end=1,limits=c(0,1),option="F") + scale_y_reverse() + theme_classic() + xlab("") + ylab(""))
  dev.off()
  return(list(estimatedCellularity=cellularityEstimate))
}
#todo: adapt with median vars (Jul 19)
#also consider redesigning this function
estimateSpotCopyNumber <- function(inputMatrix,spatialCoord,normalizedSegments,segmentMeans,segmentChoice="chr7q",quantileProb=0.3,numSpots = 500,numComponents=3,gainThreshold=3,estimatedCellularity=0.80,sdContract=2.0)
{
  library(mixtools)
  #todo: estimate max n.components
  #median # of components <- median(rawSums)
  
  #normals
  #for_sort
  #todo: feed simulated data
  set.seed(42)
  
  temp12 = as.matrix(inputMatrix %>% dplyr::select(-cpg,-mean))
  flat_list = bind_cols(data.frame(temp12),data.frame(chrom=normalizedSegments$chrom)) %>% group_by(chrom) %>% summarise_if(is.numeric,list(cutAverage))
  for_sort = as.matrix(column_to_rownames(flat_list,var="chrom"))
  sds = apply(flat_list %>% dplyr::select(-chrom),1,sd)
  
  #so far so good
  #this approach works for high cellularity samples
  #0.3 is ok for high cellularity, closer to 0.5 for normcore or 0.4
  mean_v = median(apply(flat_list %>% dplyr::select(-chrom),1,quantile,probs=quantileProb))
  print(mean_v)
  print(sds)
  #?quantile
  #mean(sds)
  #rgamma(shape=(mean1/sd1)^2,rate=(mean1/(sd1)^2),n=500)
  sd_v = median(sds)
  contractFactorSd = 2.4/(2*2^log(1 + sdContract*sd_v/mean_v,base=2))
  #contractFactorSd = 1
  print(contractFactorSd)
  #print(head(for_sort[1:10,1:10]))
  #print(sweep(for_sort,1,contractFactorSd,'*'))
  #for_sort = sweep(for_sort,1,contractFactorSd,'*')
  #print(head(for_sort[1:10,1:10]))
  normalized_vals = rgamma(shape=(mean_v/sd_v)^2,rate=(mean_v/(sd_v)^2),n=numSpots) ## rnorm(numSpots,mean=mean_v,sd=median(sds)/4) #/sqrt(nrow(mean_of_means)-1)) #/nrow(mean_of_means))
  
  
  #str_c(with_means$chrom,with_means$pos,sep="_")
  #TWO OR 3 COMPS
  n.components<-numComponents
  #lambda params
  lambdaParams = c(estimatedCellularity,(1-estimatedCellularity)*rep(1,n.components-1)/(n.components-1))
  print(lambdaParams)
  fit<-gammamixEM(c(normalized_vals,for_sort[segmentChoice,]),lambda=lambdaParams,maxit = 5000)
  print(fit$lambda)
  params_1<-data.frame(t(fit$gamma.pars)) %>% mutate(mean=alpha*beta,sd=sqrt(alpha*(beta^2)),lambda=fit$lambda)
  params_1<-params_1 %>% arrange(lambda)
  params_1 = slice_tail(params_1,n=2)
  print(params_1)
  #compute probabilities for each value in the model and choose best component
  
  #PLOT V2 FROM INTERNET
  #https://stackoverflow.com/questions/38831436/graphical-output-of-density-for-the-function-gammamixem-package-mixtools
  mix.object <- fit
  
  k    <- ncol(mix.object$posterior)
  x    <- sort(mix.object$x)
  a    <- hist(x, plot = T)
  maxy <- 1.8*max(a$density) #,mix.object$lambda/mix.object$sigma) may need to adapt this fro Gamma
  
  main2 <- "Density Curves"
  xlab2 <- "Data" 
  col2  <- 2:(k+1) 
  
  
  #dev.off()
  pdf(sprintf("~/temp_data%s_%s.pdf",scCNVCaller$outPrefix,segmentChoice),width=5,height=3.5)
  hist(x, prob = TRUE, main = main2, xlab = xlab2, 
       ylim = c(0,maxy),breaks=50)
  for (i in 1:k) {
    print(lines(x, mix.object$lambda[i] * 
                  dgamma(x,shape=mix.object$gamma.pars[1,i],scale=mix.object$gamma.pars[2,i])))
  }
  dev.off()
  #ABOVE WORKS BUT WE NEED SOMETHING ELSE
  
  ##WHAT ABOUT ACTUAL SPECTRAL UNMIXING THINGS -- can we estimate based on ratios
  estimatedCN = 2*(params_1$mean[2]/params_1$mean[1])
  mean_for_calc = params_1$mean[1]
  #print(params_1$mean[2]/params_1$mean[1])
  #print(params_1$mean[1])
  #print(params_1$mean[2])
  #if lambda iffy (<0.66)
  print(params_1$lambda[2])
  if (params_1$lambda[2] < 0.66 | quantileProb >= 0.45)
  {
    print("recalculating mean")
    #print(for_sort[segmentChoice,1:5])
    #print(for_sort[,segmentChoice])
    #print(t(for_sort)[,segmentChoice])
    paramShift = mean(for_sort[segmentChoice,]) - mean_v
    print(paramShift)
    if (paramShift > 0.08)
    {
      estimatedCN = 2*(max(params_1$mean)/min(params_1$mean))
      mean_for_calc = min(params_1$mean)
    }
    else if (paramShift < 0.08)
    {
      estimatedCN = 2*(min(params_1$mean)/max(params_1$mean))
      mean_for_calc = max(params_1$mean)
    }
    print(estimatedCN)
    print(mean_for_calc)
  }
  #apply(fit$posterior,1,which.max)
  #estimate of cellularity here is 91% for 4275 and 80% for 4218
  #TODO: adapt for chromosome losses
  optimalLogratio = log(ceiling(estimatedCN)/2,base=2)
  if (estimatedCN<2)
  {
    optimalLogratio = log(floor(estimatedCN)/2,base=2)
  }
  if (estimatedCN>2 & estimatedCN<gainThreshold)
  {
    estimatedCN = gainThreshold
    optimalLogratio = log(ceiling(estimatedCN)/2,base=2)
  }
  print(optimalLogratio)
  print(estimatedCN)
  print(mean_for_calc)
  #flip if negative
  #if (params_1$mean[2]<mean_v)
  #{
  #  estimatedCN = 2^(params_1$mean[1]/params_1$mean[2])
  #  optimalLogratio = log(floor(estimatedCN)/2,base=2)
  #  print(estimatedCN)
  #  print(optimalLogratio)
  #}
  cellularityEstimate = 1-(optimalLogratio - contractFactorSd*log(for_sort[segmentChoice,]/mean_for_calc,base=2)) / optimalLogratio
  cellularityEstimate[cellularityEstimate<0]=0
  cellularityEstimate[cellularityEstimate>1]=1
  
  #mean estimate is 70% purity for 4218 -- this seems more appropriate
  #TODO: test for a loss
  
  #is subtracting two from a gain better
  spatial_coord<-spatialCoord %>% mutate(barcode=sprintf("%s-1",barcode))
  to_merge = rownames_to_column(data.frame(cellularity=cellularityEstimate),
                                var="barcode") %>% mutate(barcode=str_replace(barcode,"[.]1","-1"))
  print(head(to_merge))
  spatial_cellularity = left_join(spatial_coord,
                                  to_merge,by="barcode")
  spatial_cellularity = spatial_cellularity %>% dplyr::filter(blank==1)
  
  #ggplot(spatial_cellularity,aes(x,y,color=cellularity)) + geom_point() + scale_color_viridis_c(begin=0,end=1,limits=c(0,1),option="A")
  pdf(sprintf("%s%s_cellularity_and_mean_%s_vals.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix,segmentChoice),width=5,height=4.5)
  print(ggplot(spatial_cellularity,aes(x,y,color=cellularity)) + geom_point() + scale_color_viridis_c(begin=0,end=1,limits=c(0,1),option="A") + scale_y_reverse())
  #OMIT THIS
  #FIX THIS TO CORRECT CP 
  #ADJUST FOR SPREAD
  #mean_sds = apply(t(column_to_rownames(segmentMeans,
  #                                      var="chrom") %>% dplyr::select(-cpg)),2,sd)
  #chrom_sds
  #print(mean_sds)
  #mean_sds_med = median(colMeans(segmentMeans %>% dplyr::select(-chrom,-cpg)))
  
  #segmentMeans2 = segmentMeans %>% mutate(across(ends_with("-1"),~ .x * contractFactorMean))
  #print(head(segmentMeans2))
  #print(median(colMeans(segmentMeans %>% dplyr::select(-chrom,-cpg))))
  #for_logratio = sweep(column_to_rownames(segmentMeans %>% dplyr::select(-cpg),var="chrom"),2,median(colMeans(segmentMeans %>% dplyr::select(-chrom,-cpg))),FUN='/')
  #print(head(for_logratio)[1:10,1:10])
  
  #for_logratio = sweep(column_to_rownames(segmentMeans %>% dplyr::select(-cpg),var="chrom"),1,median(colMeans(segmentMeans %>% dplyr::select(-chrom,-cpg))),FUN='/')
  #print(head(for_logratio)[1:10,1:10])
  
  #contractFactorMean = 2.4/(2*(sdContract*median(mean_sds)/mean_sds_med))
  #contractFactorMean = 2.4 / (2*2^(1.5*sd(colMeans(segmentMeans %>% dplyr::select(-chrom,-cpg)))))
  #print(contractFactorMean)
  #contractFactorMean = 1
  
  #print(head(for_logratio))
  #to_merge = rownames_to_column(data.frame(t(2*2^(log(for_logratio^(1/contractFactorMean),base=2))),check.names = F),
  #                              var="barcode")  #%>% mutate(barcode=str_replace(barcode,"-1",""))
  #spatial_means = left_join(spatial_coord,
  #                          to_merge,by="barcode")
  #spatial_means = spatial_means %>% dplyr::filter(blank==1)
  #ggplot(spatial_means,aes(x,y,color=.data[[segmentChoice]])) + geom_point() + scale_color_viridis_c(begin=0,end=1,limits=c(0,5))
  #library(scales)
  #print(ggplot(spatial_means,aes(x,y,color=.data[[segmentChoice]])) + geom_point() + scale_color_gradient2(low=muted("blue"),high=muted("red"),midpoint=2,limits=c(0,4)) + scale_y_reverse())
  dev.off()
  return(list(estimatedCellularity=cellularityEstimate,rawValues=for_sort[segmentChoice,]))
}

makeSpatialCnvPlot <- function(positionFile,segmentData,segmentName,scaleMax=4)
{
  spatial_coord<-read.csv(positionFile,header=FALSE)
  colnames(spatial_coord)<-c("barcode","blank","x","y","xcoord","ycoord")
  spatial_plot = left_join(spatial_coord,
                           rownames_to_column(data.frame(segmentData),var="barcode") %>% mutate(barcode=str_remove(barcode,"[-.]1")),
                           by="barcode") %>% dplyr::filter(blank==1)
  plot1 = ggplot(spatial_plot,aes(x,y,color=.data[[segmentName]])) + geom_point() + scale_y_reverse() + scale_color_gradient2(midpoint = 2,low = muted("blue"),high=muted("red"),limits=c(0,scaleMax)) + theme_classic()
  return(plot1)
}
cluster_information = readRDS("~/2025-aug-bayesspace/all_samples_clusters_and_domains_with_coords.Rds")
#filter SM4449 and SM4275
sm4275 = cluster_information |> dplyr::filter(sample=="SM4275")
sm4449 = cluster_information |> dplyr::filter(sample=="SM4449")
write.csv(sm4275,file="~/2025-aug-bayesspace/source/fig2b_sm4275_data.csv",quote=F,row.names=T)
write.csv(sm4449,file="~/2025-aug-bayesspace/source/fig2c_sm4449_data.csv",quote=F,row.names=T)

library(ggplot2)
#check these are correct
ggplot(sm4449,aes(x=row,y=col,colour=cluster)) + geom_point()

#domain IDs and size
library(tidyverse)
tmp1 = cluster_information |> group_by(sample,domainId) |> summarise(domainSize=n()) |> filter(domainSize>5) |> group_by(sample) |> summarise(domainSize=mean(domainSize))
domainNumber = cluster_information |> group_by(sample,domainId) |> summarise(domainSize=sum(domainId)) |> filter(domainSize>5) |> summarise(domains=n())
ggplot(left_join(tmp1,domainNumber),aes(x=domains,y=domainSize)) + geom_point()
dev.off()

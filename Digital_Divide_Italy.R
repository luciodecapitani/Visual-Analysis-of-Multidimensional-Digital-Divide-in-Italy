########################################################################################################################
### M. Fattore, L. De Capitani, "A lattice-based visual analysis of multidimensional digital divide in Italy"
###
### R script reproducing the figures, the tables and the numbers of the paper (see README.md for the instructions).
### Data: Istat, survey "Aspetti della vita quotidiana", year 2023, public-use microdata file (mIcro.STAT). The file is not
### included in the repository: it must be downloaded from the Istat website and saved in this folder as Multiscopo-2023.txt
########################################################################################################################
#required packages, both on CRAN (the package POSAC is only needed to run POSAC again: see the last section but one)
#install.packages(c("poseticDataAnalysis","viridis"))
library(poseticDataAnalysis)

#file containing the "POsetDR.plot" function (it loads the package viridis)
source("OBE_plot_v4.R")

options(width=150)

#folders of the results (files are named after the numbers of figures and tables in the paper)
dir.create("figures", showWarnings=FALSE)
dir.create("tables", showWarnings=FALSE)

#auxiliary function to build the frequency distribution of observed profiles
profiles_freq_dist_weighted<-function(matrix, weights){
  #matrix is the dataframe containing the list of observed profiles
  #weights is the vector of sample weights of each observed profiles
  k<-ncol(matrix)
  #Transforming profiles into integer numbers
  dec_profiles<-as.matrix(matrix)%*%(2^((k:1)-1))
  #building the frequency distribution of observed profiles (frequencies obtained from sample weights)
  observed_profiles_list<-sort(unique(dec_profiles))
  freq<-freq_W<-vector(length=length(observed_profiles_list))
  for(i in 1:length(observed_profiles_list)){
    freq_W[i]<-sum(weights*(dec_profiles==observed_profiles_list[i]))
    freq[i]<-sum(dec_profiles==observed_profiles_list[i])
  }
  obs_Profiles<-t(sapply(observed_profiles_list ,function(x){ as.integer(intToBits(x))})[k:1,])
  return(list(obs_Profiles,freq,freq_W))
}

#sampling errors (Appendix C): the public microdata file does not include stratum and primary sampling unit
#identifiers, so standard errors are approximated with the generalized variance function provided by Istat
#for estimates on persons at national level ("Aspetti della vita quotidiana - Anno 2023. Aspetti metodologici
#dell'indagine", Prospetto 2): relative standard error of an estimated absolute frequency Y = sqrt(exp(a+b*log(Y)))
gvf_rel<-function(Y, a=9.511682, b=-1.158891) ifelse(Y>0, sqrt(exp(a+b*log(Y))), NA)
#standard error of a share p (same unit as p), Y being the estimated number of persons with the characteristic
#(COEFIN is expressed in ten-thousandths of a person: Y must be computed from COEFIN/10000)
gvf_se_share<-function(p, Y) p*gvf_rel(Y)


#Loading original data
data_file<-"Multiscopo-2023.txt"
if(!file.exists(data_file)) stop("Data file ",data_file," not found: download the Istat microdata as explained in README.md")
df<-read.table(file=data_file, header=T, sep="\t")
#the file used in the paper has 41750 records and 708 variables
if(!identical(dim(df),c(41750L,708L))) warning("The data file differs from the one used in the paper: results may change")

#selecting the variables of interest
#(the six digital-life items, the filter question on the last internet use,
# age class, education level and final sampling weight)
six<-c("INCOMU5","INCOMU6","INTATT8","INTATT11","PA_SE","INTCOM")
all<-c(six,"INTTEMPO","ISTRMi","ETAMi","COEFIN")
#restricting to the population aged 14 and over (ETAMi>=5): the six items are
#asked to individuals aged 14+ who used the internet in the last three months
Pop14<-df[df$ETAMi>=5, all]

########################################################################
### Analytical sample and excluded units (Section 3)
########################################################################
#complete cases on the six variables used in the analysis
complete6<-complete.cases(Pop14[,six])
#recent internet users (last use of the internet in the last three months)
recent_user<-!is.na(Pop14$INTTEMPO) & Pop14$INTTEMPO==1

cat("Population aged 14+ (sample units):", nrow(Pop14), "\n")
cat("Recent internet users:", sum(recent_user), "\n")
cat("Analytical sample (complete on the six items):", sum(complete6), "\n")
cat("Units in the analytical sample who are not recent internet users:", sum(complete6 & !recent_user), "\n")
cat("Recent internet users with item non-response on the six items:", sum(recent_user & !complete6), "\n")

#weighted shares, within a group, of: analytical sample, recent users with
#item non-response, units not using the internet recently (or with missing filter)
excl_table<-function(sel){
  w<-Pop14$COEFIN[sel]
  c(n_14plus=sum(sel),
    n_analysed=sum(sel & complete6),
    share_analysed=sum(w*complete6[sel])/sum(w),
    share_item_nonresp=sum(w*(recent_user[sel] & !complete6[sel]))/sum(w),
    share_not_recent_users=sum(w*(!recent_user[sel]))/sum(w))
}
age_groups<-list("14-17"=c(5,6),"18-24"=c(7,8),"25-44"=c(9,10),
                 "45-59"=c(11,12),"60-74"=c(13,14),"75+"=c(15))
#education level (ISTRMi): code 10 also includes individuals with no degree (code 11 of the Istat classification
#does not occur in the file); code 99 = education level not available: these units are kept in the global and age
#analyses, but excluded from the education groups
edu_groups<-list("Bachelor's or Master's degree"=1,"High-school degree"=7,
                 "Middle-school degree"=9,"Elementary-school degree or no degree"=10,
                 "ISTRMi = 99"=99)
Excluded<-rbind(Total=excl_table(rep(TRUE,nrow(Pop14))),
                t(sapply(age_groups,function(a) excl_table(Pop14$ETAMi %in% a))),
                t(sapply(edu_groups,function(e) excl_table(Pop14$ISTRMi %in% e))))
print(round(Excluded,3))

#analytical sample
Data<-Pop14[complete6,]
#original e-commerce variable, kept for descriptive purposes
INTCOM_orig<-Data$INTCOM

#Binarization of non binary variables
Data$INTCOM<-(Data$INTCOM<=1)*1
Data$INCOMU5<-(Data$INCOMU5==2)*1
Data$INCOMU6<-(Data$INCOMU6==8)*1
Data$INTATT11<-(Data$INTATT11==2)*1
Data$INTATT8<-(Data$INTATT8==2)*1
Data$PA_SE<-(Data$PA_SE==6)*1


#########################
#Final Variables selection
#########################
mantenute<-c(six,"ISTRMi","ETAMi","COEFIN")
Data3<-Data[, (names(Data) %in% mantenute)]
Data_def<-Data3[, six]

#weighted shares of 1s of the six binary variables in the analytical sample
round(apply(Data_def,2,function(x) sum(Data$COEFIN*x)/sum(Data$COEFIN)),4)
#weighted share of units who never bought online (original INTCOM = 4)
round(sum(Data$COEFIN*(INTCOM_orig==4))/sum(Data$COEFIN),4)



#######################################################################################################################
#######################################################################################################################
#######################################################################################################################
######  Global analysis (Figure 2 and Table 2)
#######################################################################################################################
#######################################################################################################################
#######################################################################################################################
#defining the weights vector
weights<-Data[,"COEFIN"]/sum(Data[,"COEFIN"])

B<-profiles_freq_dist_weighted(Data_def,weights)

#computing the optimal map
res<-OptimalBidimensionalEmbedding(B[[1]], B[[3]])

#global loss value
res$bestLossValue

names<-c("Email","Snet","Info","Bank","Padm","Ecomm")
N<-10000
#visualization of the optimal embedding (all observed profiles are drawn);
#the figures of the paper are saved as PDF files in the folder figures
pdf("figures/Figure_2_global_map.pdf", width = 606/72, height = 583/72)
POsetDR.plot(res, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = T, Profiles_col = "black",
             varNames = names,
             Profiles_expand=c(1,1), title = "", type= "bubbles_and_approximation", expandY = c(0.1,0.1),expandX = c(0.1,0.1),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = "viridis") #plasma, turbo
dev.off()

#Table 2, most frequent profiles: weighted share (with GVF standard error), quadrant of the map and
#approximation error (profiles are coded as Email, Snet, Info, Bank, Padm, Ecomm)
br<-res$bestRepresentation
prof_bits<-t(sapply(br$profiles,function(x) as.integer(intToBits(x))[6:1]))
prof_lab<-apply(prof_bits,1,paste,collapse="")
#check: shares returned by the algorithm coincide with those computed directly from the data
stopifnot(all(abs(br$weights-sapply(prof_lab,function(l) sum(weights*(apply(Data_def,1,paste,collapse="")==l))))<1e-12))
N_pop<-sum(Data$COEFIN)/1e4
Profiles_table<-data.frame(profile=prof_lab,
                           activities=apply(prof_bits,1,function(b) if(sum(b)==0) "none" else paste(names[b==1],collapse=", ")),
                           quadrant=c("BL","BR","TL","TR")[1+prof_bits[,2]+2*prof_bits[,4]],
                           share=100*br$weights,
                           se=gvf_se_share(100*br$weights,br$weights*N_pop),
                           error=br$error)
Profiles_table<-Profiles_table[order(-Profiles_table$share),]
Profiles_table$cum_share<-cumsum(Profiles_table$share)
Profiles_table[,c("share","se","cum_share")]<-round(Profiles_table[,c("share","se","cum_share")],2)
Profiles_table$error<-round(Profiles_table$error,3)
print(head(Profiles_table,20),row.names=FALSE)
write.csv(Profiles_table,"tables/Table_2_profiles.csv",row.names=FALSE)


########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Decomposed analysis: subdivision by age (Figure 3)
########################################################################################################################
########################################################################################################################
########################################################################################################################

###############################################################
### age classes
###############################################################
E1<-which(Data3$ETAMi %in% c(5,6)) #14-17
E2<-which(Data3$ETAMi %in% c(7,8)) #18-24
E3<-which(Data3$ETAMi %in% c(9,10)) #25-44
E4<-which(Data3$ETAMi %in% c(11,12)) #45-59
E5<-which(Data3$ETAMi %in%c(13,14)) #60-74
E6<-which(Data3$ETAMi %in%c(15)) #75+

#14-17
B<-profiles_freq_dist_weighted(Data_def[E1,],weights[E1]/sum(weights[E1]))
resE1<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#18-24
B<-profiles_freq_dist_weighted(Data_def[E2,],weights[E2]/sum(weights[E2]))
resE2<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#25-44 
B<-profiles_freq_dist_weighted(Data_def[E3,],weights[E3]/sum(weights[E3]))
resE3<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#45-59
B<-profiles_freq_dist_weighted(Data_def[E4,],weights[E4]/sum(weights[E4]))
resE4<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#60-74
B<-profiles_freq_dist_weighted(Data_def[E5,],weights[E5]/sum(weights[E5]))
resE5<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#75+
B<-profiles_freq_dist_weighted(Data_def[E6,],weights[E6]/sum(weights[E6]))
resE6<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

###############################################################
### plotting the maps for all age classes
###############################################################
titoli<-c("14-17","18-24","25-44","45-59","60-74","75+")
rampa<-"viridis"
pdf("figures/Figure_3_age.pdf", width = 497/72, height = 728/72)
par(mfrow = c(3, 2), mai=c(0.1,0.1,0.1,0.1))
POsetDR.plot(resE1, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames = names,
             Profiles_expand=c(1,1), title = titoli[1], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resE2, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames = names,
             Profiles_expand=c(1,1), title = titoli[2], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resE3, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames = names,
             Profiles_expand=c(1,1), title = titoli[3], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resE4, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames = names,
             Profiles_expand=c(1,1), title = titoli[4], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resE5, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames = names,
             Profiles_expand=c(1,1), title = titoli[5], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resE6, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames = names,
             Profiles_expand=c(1,1), title = titoli[6], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
dev.off()


#########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Decomposed analysis: subdivision by education level (Figure 4)
########################################################################################################################
########################################################################################################################
########################################################################################################################


T1<-which(Data3$ISTRMi %in% c(1)) #Bachelor's or Master's degree
T2<-which(Data3$ISTRMi %in%c(7)) #High-school degree
T3<-which(Data3$ISTRMi %in%c(9)) #Middle-school degree
T4<-which(Data3$ISTRMi %in%c(10)) #Elementary-school degree or no degree

#Bachelor's or Master's degree
B<-profiles_freq_dist_weighted(Data_def[T1,],weights[T1]/sum(weights[T1]))
resT1<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#High-school degree
B<-profiles_freq_dist_weighted(Data_def[T2,],weights[T2]/sum(weights[T2]))
resT2<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#Middle-school degree
B<-profiles_freq_dist_weighted(Data_def[T3,],weights[T3]/sum(weights[T3]))
resT3<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

#Elementary-school degree or no degree
B<-profiles_freq_dist_weighted(Data_def[T4,],weights[T4]/sum(weights[T4]))
resT4<-BidimentionalPosetRepresentation(as.matrix(B[[1]]), B[[3]], res$bestVariablesPriority)

###############################################################
### plotting the maps for all degrees
###############################################################
titoli<-c("Bachelor's or Master's degree","High-school degree","Middle-school degree","Elementary-school degree or no degree")
rampa<-"viridis"
pdf("figures/Figure_4_education.pdf", width = 497/72, height = 497/72)
par(mfrow = c(2, 2), mai=c(0.2,0.2,0.2,0.2))
POsetDR.plot(resT1, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames =  names,
             Profiles_expand=c(1,1), title = titoli[1], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resT2, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames =  names,
             Profiles_expand=c(1,1), title = titoli[2], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resT3, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black", 
             varNames =  names,
             Profiles_expand=c(1,1), title = titoli[3], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa) 
POsetDR.plot(resT4, N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black",
             varNames =  names,
             Profiles_expand=c(1,1), title = titoli[4], type= "bubbles", expandY = c(9.5,9.5),expandX = c(9.5,9.5),
             points_col="black", center_col= NA, center_pch = 16, points_cex = 0.3,
             center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa)
dev.off()


########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Education within age bands (Figure 5): maps by education level within the 45-59 and 60-74 age groups
########################################################################################################################
########################################################################################################################
########################################################################################################################
#age and education are associated: conditioning on broad age bands shows whether the education gradient persists
band_list<-list("45-59"=c(11,12),"60-74"=c(13,14))
edu_list<-list("Bachelor's or Master's degree"=1,"High-school degree"=7,"Middle-school degree"=9,"Elementary-school degree or no degree"=10)
resAE<-list(); infoAE<-NULL
for(e in names(edu_list)) for(b in names(band_list)){
  g<-which(Data3$ETAMi %in% band_list[[b]] & Data3$ISTRMi %in% edu_list[[e]])
  Bg<-profiles_freq_dist_weighted(Data_def[g,],weights[g]/sum(weights[g]))
  resAE[[paste(b,e,sep=", ")]]<-BidimentionalPosetRepresentation(as.matrix(Bg[[1]]), Bg[[3]], res$bestVariablesPriority)
  #sample size, weighted share of the group not represented in the map, quadrant (Bank by Snet) and profile shares
  w<-weights[g]/sum(weights[g]); D<-Data_def[g,]
  sel14<-Pop14$ETAMi %in% band_list[[b]] & Pop14$ISTRMi %in% edu_list[[e]]
  infoAE<-rbind(infoAE, data.frame(age=b, education=e, n=length(g),
                                   not_recent_users=100*unname(excl_table(sel14)["share_not_recent_users"]),
                                   TR=100*sum(w*(D$INTATT11==1 & D$INCOMU6==1)), TL=100*sum(w*(D$INTATT11==1 & D$INCOMU6==0)),
                                   BR=100*sum(w*(D$INTATT11==0 & D$INCOMU6==1)), BL=100*sum(w*(D$INTATT11==0 & D$INCOMU6==0)),
                                   p111111=100*sum(w*(rowSums(D)==6)), p000000=100*sum(w*(rowSums(D)==0)),
                                   at_least_5=100*sum(w*(rowSums(D)>=5))))
}
infoAE[,4:11]<-round(infoAE[,4:11],1)
print(infoAE)

#maps (landscape figure): rows = age bands, columns = education levels (row and column labels in the outer margins)
col_titles<-c("Bachelor's or Master's degree","High-school degree","Middle-school degree",
              "Elementary-school degree\nor no degree")
pdf("figures/Figure_5_education_within_age.pdf", width = 1023/72, height = 503/72)
par(mfcol = c(2, 4), mai=c(0.1,0.1,0.1,0.1), omi=c(0,0.4,0.55,0))
par(cex = 1)   #after mfcol, which would reduce the size of the labels
for(i in seq_along(resAE)){
  POsetDR.plot(resAE[[i]], N=N, k=6, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black",
               varNames = names, Profiles_expand=c(1,1), title = "", type= "bubbles",
               expandY = c(9.5,9.5),expandX = c(9.5,9.5), points_col="black", center_col= NA, center_pch = 16,
               points_cex = 0.3, center_cex = 0.4, jitter_amount = 3, expand_radius = 30.5, rampPalette = rampa)
}
mtext(col_titles, side = 3, outer = TRUE, at = (1:4 - 0.5)/4, line = 0.4, padj = 0, font = 2, cex = 1.2)
mtext(paste("Age", names(band_list)), side = 2, outer = TRUE, at = c(0.75, 0.25), line = 0.6, font = 2, cex = 1.2)
dev.off()


########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Robustness check (Appendix B.1; Figures 6-8): analysis without the leisure-type items Snet and Info
########################################################################################################################
########################################################################################################################
########################################################################################################################
#same analytical sample, four service/communication-oriented items: Email, Bank, Padm, Ecomm
four<-c("INCOMU5","INTATT11","PA_SE","INTCOM")
names4<-c("Email","Bank","Padm","Ecomm")
Data_def4<-Data_def[, four]

B4<-profiles_freq_dist_weighted(Data_def4,weights)
res4<-OptimalBidimensionalEmbedding(B4[[1]], B4[[3]])
#global loss value, its range over the 4!/2=12 candidate maps and optimal variable priority (indexes refer to names4)
res4$bestLossValue
round(range(res4$allLoss),4)
names4[res4$bestVariablesPriority]

#maps conditional on age and education groups, built on the optimal global 4-variable map
groups4<-list("14-17"=E1,"18-24"=E2,"25-44"=E3,"45-59"=E4,"60-74"=E5,"75+"=E6,
              "Bachelor's or Master's degree"=T1,"High-school degree"=T2,
              "Middle-school degree"=T3,"Elementary-school degree or no degree"=T4)
res4_groups<-lapply(groups4,function(g){
  Bg<-profiles_freq_dist_weighted(Data_def4[g,],weights[g]/sum(weights[g]))
  BidimentionalPosetRepresentation(as.matrix(Bg[[1]]), Bg[[3]], res4$bestVariablesPriority)
})

#weighted shares (%) of the 16 profiles (Email, Bank, Padm, Ecomm), overall and by group
lab16<-sapply(0:15,function(p) paste(as.integer(intToBits(p))[4:1],collapse=""))
share4<-function(g){
  dec<-as.matrix(Data_def4[g,])%*%(2^(3:0))
  w<-weights[g]/sum(weights[g])
  sapply(0:15,function(p) 100*sum(w*(dec==p)))
}
Shares4<-rbind(Total=share4(seq_len(nrow(Data_def4))), t(sapply(groups4,share4)))
colnames(Shares4)<-lab16
print(round(Shares4,1))

#weighted shares (%) of the four quadrants of the 4-variable map, overall and by group
#(the optimal map is returned in $bestRepresentation, the conditional maps in $representation;
# with priority Padm, Bank, Email, Ecomm the right half collects Padm=1 and the top half Ecomm=1)
quad4<-function(r){
  br<-if(!is.null(r$bestRepresentation)) r$bestRepresentation else r$representation
  f<-br[,4]/sum(br[,4])
  100*c(TR=sum(f[br[,2]>8 & br[,3]>8]), TL=sum(f[br[,2]<=8 & br[,3]>8]),
        BR=sum(f[br[,2]>8 & br[,3]<=8]), BL=sum(f[br[,2]<=8 & br[,3]<=8]))
}
print(round(rbind(Total=quad4(res4), t(sapply(res4_groups,quad4))),1))

#structural opposition: online banking without e-commerce vs e-commerce without online banking (incomparable profiles)
bank_no_ecomm<-lab16[substr(lab16,2,2)=="1" & substr(lab16,4,4)=="0"]
ecomm_no_bank<-lab16[substr(lab16,2,2)=="0" & substr(lab16,4,4)=="1"]
print(round(cbind(Bank_noEcomm=rowSums(Shares4[,bank_no_ecomm]), Ecomm_noBank=rowSums(Shares4[,ecomm_no_bank])),1))

#global 4-variable map
pdf("figures/Figure_6_global_map_four_variables.pdf", width = 606/72, height = 583/72)
POsetDR.plot(res4, N=N, k=4, Grid = T, Grid_col = "darkgray", Profile = T, Profiles_col = "black",
             varNames = names4, Profiles_expand=c(1,1), title = "", type= "bubbles_and_approximation",
             expandY = c(0.1,0.1),expandX = c(0.1,0.1), points_col="black", center_col= NA, center_pch = 16,
             points_cex = 0.3, center_cex = 0.4, jitter_amount = 3, expand_radius = 7.6, rampPalette = "viridis")
dev.off()

#4-variable maps by age (same layout as Figure 3) and by education level (same layout as Figure 4)
plot4_group<-function(r, tit){
  POsetDR.plot(r, N=N, k=4, Grid = T, Grid_col = "darkgray", Profile = F, Profiles_col = "black",
               varNames = names4, Profiles_expand=c(1,1), title = tit, type= "bubbles",
               expandY = c(2.4,2.4),expandX = c(2.4,2.4), points_col="black", center_col= NA, center_pch = 16,
               points_cex = 0.3, center_cex = 0.4, jitter_amount = 3, expand_radius = 7.6, rampPalette = rampa)
}
pdf("figures/Figure_7_age_four_variables.pdf", width = 497/72, height = 728/72)
par(mfrow = c(3, 2), mai=c(0.1,0.1,0.1,0.1))
for(i in 1:6) plot4_group(res4_groups[[i]], names(res4_groups)[i])
dev.off()
pdf("figures/Figure_8_education_four_variables.pdf", width = 497/72, height = 497/72)
par(mfrow = c(2, 2), mai=c(0.2,0.2,0.2,0.2))
for(i in 7:10) plot4_group(res4_groups[[i]], names(res4_groups)[i])
dev.off()


########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Use of online services and indicators of need, within age bands (Table 3)
########################################################################################################################
########################################################################################################################
########################################################################################################################
#population aged 14+, including non-users of the internet
need_vars<-c("INTTEMPO","INTATT11","PA_SE","PA_PRE","SALUTE","CRONI","RISEC","ETAMi","COEFIN")
PN<-df[df$ETAMi>=5, need_vars]
PN$user<-!is.na(PN$INTTEMPO) & PN$INTTEMPO==1
#activities: non-users are coded 0 (they did not use the internet in the last three months);
#recent users with a missing answer on the activity are excluded from the corresponding share
PN$bank<-ifelse(!PN$user, 0, ifelse(is.na(PN$INTATT11), NA, (PN$INTATT11==2)*1))  #online banking, last 3 months
PN$padm<-ifelse(!PN$user, 0, ifelse(is.na(PN$PA_SE), NA, (PN$PA_SE==6)*1))         #information from the PA, last 12 months
PN$pren<-ifelse(!PN$user, 0, ifelse(is.na(PN$PA_PRE), NA, (PN$PA_PRE==2)*1))       #appointment through a PA website, last 12 months
#indicators of need (TRUE = higher need)
PN$bad_health<-ifelse(is.na(PN$SALUTE), NA, PN$SALUTE>=4)  #self-perceived health: bad or very bad
PN$chronic<-ifelse(is.na(PN$CRONI), NA, PN$CRONI==2)       #chronic disease or long-standing health problem
PN$poor_res<-ifelse(is.na(PN$RISEC), NA, PN$RISEC>=3)      #household economic resources: scarce or absolutely insufficient

wshare<-function(x,w){k<-!is.na(x); 100*sum(w[k]*x[k])/sum(w[k])}
#shares (%) in the whole population aged 14+, by age class and education level (non-users included)
PN$ISTRMi<-df$ISTRMi[df$ETAMi>=5]
grp_all<-c(list(Total=seq_len(nrow(PN))),
           lapply(list("14-17"=5:6,"18-24"=7:8,"25-44"=9:10,"45-59"=11:12,"60-74"=13:14,"75+"=15),function(a) which(PN$ETAMi %in% a)),
           lapply(list(Univ=1,HighSch=7,Middle=9,Elem=10),function(e) which(PN$ISTRMi %in% e)))
print(round(t(sapply(grp_all,function(g) c(bank=wshare(PN$bank[g],PN$COEFIN[g]),padm=wshare(PN$padm[g],PN$COEFIN[g]),
                                           appointment=wshare(PN$pren[g],PN$COEFIN[g])))),1))
bands<-list("45-59"=11:12,"60-74"=13:14,"75+"=15)
need_table<-do.call(rbind,lapply(c("bad_health","chronic","poor_res"),function(nd){
  do.call(rbind,lapply(names(bands),function(b){
    do.call(rbind,lapply(c(FALSE,TRUE),function(v){
      S<-PN[PN$ETAMi %in% bands[[b]] & !is.na(PN[[nd]]) & PN[[nd]]==v,]
      p<-c(non_users=100-wshare(S$user*1,S$COEFIN),
           bank=wshare(S$bank,S$COEFIN), padm=wshare(S$padm,S$COEFIN), appointment=wshare(S$pren,S$COEFIN))
      #estimated numbers of persons with the characteristic, for the GVF standard errors
      Y<-c(sum(S$COEFIN[!S$user]), sum(S$COEFIN*S$bank,na.rm=T), sum(S$COEFIN*S$padm,na.rm=T), sum(S$COEFIN*S$pren,na.rm=T))/1e4
      se<-gvf_se_share(p,Y); names(se)<-paste0("se_",names(p))
      data.frame(need=nd, age=b, higher_need=v, n=nrow(S), t(p), t(se))
    }))
  }))
}))
need_table[,5:8]<-round(need_table[,5:8],1)
need_table[,9:12]<-round(need_table[,9:12],2)
print(need_table)
write.csv(need_table,"tables/Table_3_online_services_and_need.csv",row.names=FALSE)


########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Quadrant and profile shares with standard errors (Appendix C; Table 4)
########################################################################################################################
########################################################################################################################
########################################################################################################################
#groups: whole analytical sample, age groups, education levels, education levels within the 45-59 and 60-74 age groups
GR<-cbind(Total=1,
          sapply(age_groups,function(a) (Data3$ETAMi %in% a)*1),
          sapply(edu_groups[1:4],function(e) (Data3$ISTRMi %in% e)*1),
          do.call(cbind,lapply(names(band_list),function(b) sapply(edu_list,function(e)
            (Data3$ETAMi %in% band_list[[b]] & Data3$ISTRMi %in% e)*1))))
colnames(GR)[12:19]<-paste(rep(names(band_list),each=4),names(edu_list),sep=", ")
#characteristics: quadrants of the map (Bank by Snet), profiles 000000 and 111111
QP<-cbind(TR=Data_def$INTATT11*Data_def$INCOMU6, TL=Data_def$INTATT11*(1-Data_def$INCOMU6),
          BR=(1-Data_def$INTATT11)*Data_def$INCOMU6, BL=(1-Data_def$INTATT11)*(1-Data_def$INCOMU6),
          p000000=(rowSums(Data_def)==0)*1, p111111=(rowSums(Data_def)==6)*1)
w_pers<-Data$COEFIN/1e4
qp_shares<-function(w) (t(GR*w)%*%QP)/colSums(GR*w)
P_qp<-100*qp_shares(w_pers)
SE_qp<-gvf_se_share(P_qp, t(GR*w_pers)%*%QP)
Quadrants_SE<-data.frame(n=colSums(GR), round(P_qp,1), round(SE_qp,2), check.names=FALSE)
names(Quadrants_SE)[8:13]<-paste0("se_",colnames(QP))
print(Quadrants_SE)
write.csv(Quadrants_SE,"tables/Table_4_quadrants_and_standard_errors.csv")


########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Robustness check (Appendix B.2): Ecomm recoded on a twelve-month reference period
########################################################################################################################
########################################################################################################################
########################################################################################################################
#Padm is only available with a twelve-month reference period in the survey; Ecomm, derived from the question on
#the last online purchase, can be recoded on twelve months (last purchase within the last year: INTCOM <= 2)
Data_def12<-Data_def
Data_def12$INTCOM<-(INTCOM_orig<=2)*1
#weighted share of 1s of Ecomm on three and twelve months
round(100*c(Ecomm_3m=sum(weights*Data_def$INTCOM), Ecomm_12m=sum(weights*Data_def12$INTCOM)),1)

B12<-profiles_freq_dist_weighted(Data_def12,weights)
res12<-OptimalBidimensionalEmbedding(B12[[1]], B12[[3]])
res12$bestLossValue
round(range(res12$allLoss),4)
names[res12$bestVariablesPriority]
#loss and rank, under the twelve-month coding, of the map used in the paper (and vice versa)
same_pair<-function(P,v) apply(P,1,function(r) all(r==v) || all(r==rev(v)))
i_paper<-which(same_pair(res12$variablesPriority,res$bestVariablesPriority))
i_12<-which(same_pair(res$variablesPriority,res12$bestVariablesPriority))
c(loss_paper_map_12m=res12$allLoss[i_paper], rank_12m=rank(res12$allLoss)[i_paper],
  loss_12m_map_3m=res$allLoss[i_12], rank_3m=rank(res$allLoss)[i_12])

#quadrant (Bank by Snet) and profile shares, with Ecomm on three (columns *_3m) and twelve months (columns *_12m)
prof_shares<-function(D){
  QQ<-cbind(TR=D$INTATT11*D$INCOMU6, TL=D$INTATT11*(1-D$INCOMU6), BR=(1-D$INTATT11)*D$INCOMU6, BL=(1-D$INTATT11)*(1-D$INCOMU6),
            p000000=(rowSums(D)==0)*1, p111111=(rowSums(D)==6)*1, at_least_5=(rowSums(D)>=5)*1)
  100*(t(GR*w_pers)%*%QQ)/colSums(GR*w_pers)
}
Comp12<-cbind(prof_shares(Data_def)[,5:7], prof_shares(Data_def12)[,5:7])
colnames(Comp12)<-c(paste0(colnames(Comp12)[1:3],"_3m"),paste0(colnames(Comp12)[4:6],"_12m"))
print(round(Comp12,1))


########################################################################################################################
########################################################################################################################
########################################################################################################################
######  Comparison with other approaches (Appendix D; Table 5, Figures 9 and 10): count of activities, MCA, latent class analysis
########################################################################################################################
########################################################################################################################
########################################################################################################################
#all the computations are carried out on the weighted distribution of the observed profiles, with base R only
Xc<-as.matrix(Data_def[,c("INCOMU5","INCOMU6","INTATT8","INTATT11","PA_SE","INTCOM")])
colnames(Xc)<-c("Email","Snet","Info","Bank","Padm","Ecomm")
pw<-tapply(weights,apply(Xc,1,paste,collapse=""),sum)
Pc<-do.call(rbind,lapply(strsplit(names(pw),""),as.integer)); colnames(Pc)<-colnames(Xc)
pc<-as.vector(pw)
cnt<-rowSums(Pc)
quadc<-factor(ifelse(Pc[,"Bank"]==1 & Pc[,"Snet"]==1,"TR",ifelse(Pc[,"Bank"]==1,"TL",ifelse(Pc[,"Snet"]==1,"BR","BL"))),
              levels=c("TR","TL","BR","BL"))

#count of activities: share of each number of activities and quadrant shares within each number
Count_table<-cbind(Share=100*tapply(pc,cnt,sum),100*prop.table(xtabs(pc~cnt+quadc),1))
print(round(Count_table,1))
write.csv(round(Count_table,1),"tables/Table_5_count_of_activities.csv")

#weighted multiple correspondence analysis (correspondence analysis of the indicator matrix)
Qv<-ncol(Pc)
Zc<-cbind(Pc,1-Pc)[,as.vector(rbind(1:Qv,(Qv+1):(2*Qv)))]
colnames(Zc)<-as.vector(rbind(paste0(colnames(Pc),"1"),paste0(colnames(Pc),"0")))
PPc<-pc*Zc/Qv
rm_<-rowSums(PPc); cm_<-colSums(PPc)
svd_mca<-svd(diag(1/sqrt(rm_))%*%(PPc-rm_%o%cm_)%*%diag(1/sqrt(cm_)))
mca_inertia<-svd_mca$d[1:Qv]^2
round(mca_inertia,3)                                  #principal inertias (total inertia = 1)
mca_cat<-diag(1/sqrt(cm_))%*%svd_mca$v[,1:2]%*%diag(svd_mca$d[1:2]); rownames(mca_cat)<-colnames(Zc)
round(mca_cat,3)                                      #category principal coordinates
mca_prof<-diag(1/sqrt(rm_))%*%svd_mca$u[,1:2]%*%diag(svd_mca$d[1:2])
round(cov.wt(cbind(mca_prof[,1],cnt),wt=pc,cor=TRUE)$cor[1,2],3)                         #dim 1 vs count
round(cov.wt(cbind(mca_prof[,2],Pc[,"Snet"]-Pc[,"Bank"]),wt=pc,cor=TRUE)$cor[1,2],3)     #dim 2 vs Snet-Bank
dom<-outer(1:nrow(Pc),1:nrow(Pc),Vectorize(function(i,j) all(Pc[i,]<=Pc[j,]) & any(Pc[i,]<Pc[j,])))
c(dominances=sum(dom), consistent_with_dim1=mean(outer(mca_prof[,1],mca_prof[,1],"<")[dom]))

#weighted latent class analysis (EM algorithm, multiple random starts)
lca_fit<-function(P,p,K,n,nstart=30,seed=2023){
  set.seed(seed); f<-p*n; best<-NULL
  for(s in 1:nstart){
    pi<-rep(1/K,K); th<-matrix(runif(K*ncol(P),.2,.8),K); ll_old<--Inf
    for(it in 1:5000){
      lik<-exp(P%*%t(log(th))+(1-P)%*%t(log(1-th)))*rep(pi,each=nrow(P))
      post<-lik/rowSums(lik); ll<-sum(f*log(rowSums(lik)))
      wk<-post*f; pi<-colSums(wk)/sum(f)
      th<-pmin(pmax(t(wk)%*%P/colSums(wk),1e-6),1-1e-6)
      if(abs(ll-ll_old)<1e-8) break
      ll_old<-ll
    }
    if(is.null(best) || ll>best$ll) best<-list(ll=ll,pi=pi,th=th,post=post)
  }
  best$bic<- -2*best$ll+((K-1)+K*ncol(P))*log(n)
  best
}
res_lca<-lapply(1:7,function(K) lca_fit(Pc,pc,K,n=nrow(Xc),nstart=if(K==1) 1 else 30))
data.frame(K=1:7,logLik=sapply(res_lca,`[[`,"ll"),BIC=sapply(res_lca,`[[`,"bic"))
for(K in 4:6){
  b<-res_lca[[K]]; o<-order(-b$pi)
  cat("\nLatent class model with",K,"classes: class shares and item probabilities (%)\n")
  print(round(cbind(share=100*b$pi[o],100*b$th[o,]),1))
  cat("Quadrant shares (%) within the modal classes\n")
  print(round(100*prop.table(xtabs(pc~factor(match(apply(b$post,1,which.max),o))+quadc),1),1))
}

#first MCA plane: dominances shown as "above and to the right" (for both orientations of the second axis),
#weighted mean coordinates of the profiles of each quadrant and weighted share of them in the upper half-plane
d1<-outer(mca_prof[,1],mca_prof[,1],"<")
sapply(c(1,-1),function(s) sum((d1 & outer(s*mca_prof[,2],s*mca_prof[,2],"<"))[dom]))
t(sapply(levels(quadc),function(q){ i<-quadc==q
  c(share=100*sum(pc[i]), dim1=weighted.mean(mca_prof[i,1],pc[i]), dim2=weighted.mean(mca_prof[i,2],pc[i]),
    upper=100*sum(pc[i & mca_prof[,2]>0])/sum(pc[i]))}))

#Figure 9: MCA biplot (first plane, principal coordinates); profiles as circles with area proportional to their
#weighted share, colored by the quadrant of the map of Figure 2; categories 0 and 1 of each variable joined by a segment
pal<-c("#257de0","#f47230","#00b894","#f2a600","#ee7fac","#008a17")   #categorical palette (colorblind-safe)
qcol<-setNames(pal[1:4],c("TR","TL","BR","BL"))
qlab<-c(TR="TR: Bank and Snet",TL="TL: Bank, no Snet",BR="BR: Snet, no Bank",BL="BL: neither")
mca_lab<-apply(Pc,1,paste,collapse="")
rad<-sqrt(pc/max(pc))*0.17
pct<-sprintf("%.1f",100*mca_inertia[1:2]/sum(mca_inertia))
pdf("figures/Figure_9_MCA_biplot.pdf", width = 6.5, height = 6)
par(mai=c(0.8,0.8,0.2,0.2), cex=0.9)
plot(NA, xlim=range(c(mca_cat[,1],mca_prof[,1]))+c(-0.45,0.35), ylim=range(c(mca_cat[,2],mca_prof[,2]))+c(-0.15,0.15),
     asp=1, xlab=paste0("Dimension 1 (",pct[1],"%)"), ylab=paste0("Dimension 2 (",pct[2],"%)"), las=1, bty="n",
     col.axis="#666666", col.lab="#191919")
abline(h=0, v=0, col="#d9d9d9", lty=2)
o<-order(-pc)
symbols(mca_prof[o,1], mca_prof[o,2], circles=rad[o], inches=FALSE, add=TRUE,
        bg=adjustcolor(qcol[as.character(quadc[o])],0.55), fg="white", lwd=1.5)
top<-o[1:6]
text(mca_prof[top,1], mca_prof[top,2]-rad[top]-0.04, mca_lab[top], cex=0.7, col="#666666")
for(v in colnames(Pc)) segments(mca_cat[paste0(v,"0"),1], mca_cat[paste0(v,"0"),2],
                                mca_cat[paste0(v,"1"),1], mca_cat[paste0(v,"1"),2], col="#9c9c9c")
points(mca_cat[,1], mca_cat[,2], pch=ifelse(grepl("1$",rownames(mca_cat)),17,2), cex=1.1, col="#191919")
text(mca_cat[,1], mca_cat[,2], sub("([01])$","=\\1",rownames(mca_cat)), pos=ifelse(mca_cat[,1]<0,2,4), offset=0.4,
     cex=0.8, col="#191919", font=2)
legend("bottomleft", legend=c(qlab,"category 1 (activity carried out)","category 0"), bty="n", cex=0.8,
       pch=c(rep(21,4),17,2), pt.bg=c(adjustcolor(qcol,0.55),NA,NA), col=c(rep("white",4),"#191919","#191919"),
       pt.cex=c(rep(1.8,4),1,1))
dev.off()

#Figure 10: profile plots of the latent class models with four, five and six classes. Within each model the classes
#are numbered by decreasing share; the classes of the four- and five-class models take the color and symbol of the
#most similar class of the six-class model (assignment minimizing the squared distance between item probabilities)
match_classes<-function(th,th6){
  g<-as.matrix(expand.grid(rep(list(1:nrow(th6)),nrow(th))))
  g<-g[apply(g,1,function(r) !any(duplicated(r))),,drop=FALSE]
  g[which.min(apply(g,1,function(r) sum((th-th6[r,])^2))),]
}
o6<-order(-res_lca[[6]]$pi); th6<-res_lca[[6]]$th[o6,]
pch_c<-c(16,17,15,18,1,2)
pdf("figures/Figure_10_LCA_profile_plots.pdf", width = 6.5, height = 8.4)
par(mfrow=c(3,1), mai=c(0.45,0.8,0.3,2.0), cex=0.9)
for(K in 4:6){
  b<-res_lca[[K]]; o<-order(-b$pi); th<-100*b$th[o,]; sh<-100*b$pi[o]
  cl<-if(K==6) 1:6 else match_classes(b$th[o,],th6)
  plot(NA, xlim=c(1,6), ylim=c(0,100), xaxt="n", las=1, bty="n", xlab="", ylab="Probability (%)",
       col.axis="#666666", col.lab="#191919")
  title(main=paste0(c("Four","Five","Six")[K-3],"-class model",if(K==6) " (selected by the BIC)" else ""),
        adj=0, font.main=2, cex.main=1)
  abline(h=seq(0,100,20), col="#ececec")
  axis(1, at=1:6, labels=colnames(Pc), font=3, tick=FALSE, col.axis="#191919")
  for(k in 1:K) lines(1:6, th[k,], col=pal[cl[k]], lwd=2, type="o", pch=pch_c[cl[k]], cex=1.1)
  legend(6.3, 100, legend=sprintf("Class %d (%.1f%%)",1:K,sh), col=pal[cl], pch=pch_c[cl], lwd=2, bty="n",
         cex=0.85, xpd=NA)
}
dev.off()


########################################################################################################################
######  Comparison with POSAC (Appendix D; Table 6 and Figure 11)
########################################################################################################################
#POSAC (Partial Order Scalogram Analysis with base Coordinates) is computed with the R package POSAC by T. Benton, which is
#not on CRAN and is only needed if run_POSAC is TRUE (see below); the results of the paper were obtained with version 1.1.0 (GitHub commit 6aaeecfc76e643bde973c613bcdef14588e0431a):
#  install.packages("remotes")
#  remotes::install_github("CambridgeAssessmentResearch/POSAC@6aaeecfc76e643bde973c613bcdef14588e0431a")
#The functions used below (incidence matrices of the maps, classification of pairs, plots of the POSAC map) are in
#POSAC_functions.R, taken from the code of the comparison between the optimal map and POSAC in Fattore, Avellone, De Capitani.
source("POSAC_functions.R")

#POSAC with the greedy refinement takes about 25 minutes (24 minutes with R 4.6.2 under Windows 11). Its output is saved in
#POSAC_comparison.RData, together with the profile distribution it was computed from (no microdata), and it is loaded from
#this file, if available, instead of running POSAC again; set run_POSAC<-TRUE to run it anyway (the file is overwritten).
#POSAC is deterministic (it starts from four fixed configurations), so running it again gives the same result.
run_POSAC<-FALSE
#weighted distribution of the observed profiles in the whole analytical sample (B has been overwritten by the group analyses)
B_glob<-profiles_freq_dist_weighted(Data_def,weights)
if(run_POSAC || !file.exists("POSAC_comparison.RData")){
  #POSAC is run on the weighted profile frequencies rescaled to the sample size, which is the scale the package is designed
  #for (frequencies of units; its solution depends on the scale of the frequencies), with the greedy refinement
  library(POSAC)
  time_POSAC<-system.time(posac<-POSAC(B_glob[[1]], B_glob[[3]]*nrow(Data_def), greedy=TRUE))
  B_posac<-B_glob
  save(posac, B_posac, time_POSAC, file="POSAC_comparison.RData")
} else {
  load("POSAC_comparison.RData")
  #check: the saved output refers to the same profile distribution
  stopifnot(isTRUE(all.equal(B_posac, B_glob)))
}

#profiles of the optimal map, named as in the POSAC output (binary strings: Email, Snet, Info, Bank, Padm, Ecomm)
obe_names<-sapply(res$bestRepresentation[,1],function(x) int2bin(x,n_bits=6))
stopifnot(setequal(obe_names,posac$Patterns))
P_obs<-as.matrix(posac$patmat); colnames(P_obs)<-c("Email","Snet","Info","Bank","Padm","Ecomm")
w_prof<-posac$freqs/sum(posac$freqs)            #weighted shares of the profiles (order of posac$Patterns)
#incidence matrices (M[i,j]=1 if profile i is below or equal to profile j) of the Boolean lattice restricted to the observed
#profiles and of the orders induced by the POSAC map and by the optimal map (i below j if both its coordinates are not larger)
M_obs<-outer(1:nrow(P_obs),1:nrow(P_obs),Vectorize(function(i,j) all(P_obs[i,]<=P_obs[j,])))*1L
dimnames(M_obs)<-list(posac$Patterns,posac$Patterns)
M_posac<-intersection_incidence(posac$Patterns,posac$X,posac$Y)
M_map<-intersection_incidence(obe_names,res$bestRepresentation[,2],res$bestRepresentation[,3])[posac$Patterns,posac$Patterns]

#Table 6: pairs of distinct profiles correctly represented (unweighted, and weighting each pair by the product of the shares
#of its two profiles) and classification of the comparable and incomparable pairs of the Boolean lattice
POSAC_table<-t(sapply(list(POSAC=M_posac,Map=M_map),function(M)
  c(correct_unw=compare_incidence(M_obs,M)$pccorrect,correct_w=compare_incidence(M_obs,M,w_prof)$pccorrect,
    pair_classification(M_obs,M,w_prof))))
print(round(POSAC_table,2))
write.csv(round(POSAC_table,2),"tables/Table_6_POSAC.csv")

#base coordinates of POSAC: joint (X+Y) and lateral (X-Y) direction; weighted correlations with the number of activities and
#with the variables
cnt_p<-rowSums(P_obs)
J_posac<-posac$X+posac$Y; L_posac<-posac$X-posac$Y
wcor<-function(a,b) cov.wt(cbind(a,b),wt=w_prof,cor=TRUE)$cor[1,2]
round(c(J_vs_count=wcor(J_posac,cnt_p),L_vs_count=wcor(L_posac,cnt_p),L_vs_Snet_minus_Bank=wcor(L_posac,P_obs[,"Snet"]-P_obs[,"Bank"])),3)
round(sapply(list(X=posac$X,Y=posac$Y,J=J_posac,L=L_posac),function(z) apply(P_obs,2,wcor,b=z)),3)
#best separation of the two scores of each variable by a vertical (X) or horizontal (Y) line in the POSAC map: weighted share
#of the population correctly classified by the best threshold
best_split<-function(z,v){
  max(sapply(c(-Inf,sort(unique(z))),function(t){ a<-sum(w_prof[z<=t & v==0])+sum(w_prof[z>t & v==1]); max(a,1-a) }))
}
round(100*sapply(list(X=posac$X,Y=posac$Y),function(z) apply(P_obs,2,best_split,z=z)),1)
#mean POSAC coordinates of the profiles of the four quadrants of the optimal map (weighted)
quad_p<-c("BL","BR","TL","TR")[1+P_obs[,"Snet"]+2*P_obs[,"Bank"]]
round(t(sapply(split(seq_along(quad_p),quad_p),function(s)
  c(share=100*sum(w_prof[s]),X=weighted.mean(posac$X[s],w_prof[s]),Y=weighted.mean(posac$Y[s],w_prof[s])))),1)

#Figure 11: POSAC map, one panel per variable (blue: the variable scores 0; red: it scores 1); bubble areas proportional to the
#weighted shares of the profiles, on the same scale as in the global map
n_obs<-length(posac$X)
S_mai<-c(0.38,0.42,0.30,0.16); S_legend<-0.28; S_side<-6.5/3-S_mai[2]-S_mai[4]
pdf("figures/Figure_11_POSAC_map.pdf", width=6.5, height=2*(S_mai[1]+S_side+S_mai[3])+S_legend)
POSAC.itemdiagram.bubbles(posac, freqs=posac$freqs, vars=1:6, var_names=colnames(P_obs), col0="blue", col1="red",
                          panel_mai=S_mai, legend_height=S_legend, legend_cex=10/12,
                          center_cex=0.05, center_col="white", expand_radius=30.5*(n_obs+1)/2^6,
                          min_radius=0.4, lwd_circle=0.3, cex.profile=10/12, axes_by=16, Frame_lwd=1,
                          xlim=c(0,n_obs+1), ylim=c(0,n_obs+1), asp=NA)
dev.off()


########################################################################################################################
######  Saving the results
########################################################################################################################
#only aggregated results are saved (distributions of the profiles, maps, tables, fitted models): the microdata of the survey
#are not included, so that this file can be distributed
results<-c("names","res","Excluded","Profiles_table","resE1","resE2","resE3","resE4","resE5","resE6","resT1","resT2","resT3","resT4",
           "resAE","infoAE","names4","res4","res4_groups","Shares4","need_table","Quadrants_SE","res12","Comp12",
           "Pc","pc","quadc","dom","Count_table","mca_inertia","mca_cat","mca_prof","res_lca",
           "posac","M_obs","M_posac","M_map","POSAC_table")
save(list=results, file="Digital_Divide_Italy_results.RData")
writeLines(capture.output(sessionInfo()),"sessionInfo.txt")

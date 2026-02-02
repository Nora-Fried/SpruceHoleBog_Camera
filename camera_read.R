#this script processes time lapse images from Wingscape cameras deployed in the forest 
#understory at multiple sites across the INSPIRES sensor network
#code is based on the method of Fillipa et al. (2016) and is modified from the 
#phenopix tutorial at: https://www.researchgate.net/publication/289374477_phenopix_R_package_vignettes_13_base_vignette
#code written by A. Contosta, University of New Hamphire
#last modified 11/3/2022

###############
#initial setup#
###############

#call libraries
library(exiftoolr)
library(phenopix)
library(raster)
library(rgdal)
library(stringr)

#setwd
setwd("C://Users//Alix//USNH//INSPIRES_O365 - INSPIRES_NSF//Theme1//Processing//Sensor Network Data//THF Data//Camera Data//2021")

#########################
#create folder structure#
#########################

#use structureFolder () function create folder structure to facilitate image processing. The root folder should
#be unique to each site and year for which there are data

#the structureFolder() function creates the following subfolders:
# /IMG, which contains all images
# /REF, which contains image used for drawing the ROI
# /ROI, which contains data on the region of interest
# /VI, which contains the extracted vegetation indices

#NOTE that if these subfolders already exist in the file directory, the structureFolder function will throw
#a warning but will not overwrite any data

my.path = structureFolder(path = getwd(), showWarnings = FALSE)

##########################################
#copy image files into the /IMG subfolder#
##########################################

#list directories within incoming camera data folder
dirs = list.dirs(path = "C://Users//Alix//USNH//INSPIRES_O365 - INSPIRES_NSF//Theme1//Incoming//Sensor Network Data//THF Data//Camera Data")

#list files contained within each incoming directory
for(i in 2:length(dirs)){#
  files = list.files(path = dirs[i])
  #for each file, extract original time stamp metadata
  for(j in 1:length(files)){
    ts = exif_read(paste(dirs[i], files[j], sep = "//"))$DateTimeOriginal 
  #make ts into a posix-compliant object
    tsp = as.POSIXct(strptime(ts, "%Y:%m:%d %H:%M:%S", tz = "EST"))

  #for THF in 2021 correct time stamp. Useful if time stamp on images is off.
  #in this case, we were off by one month until 4/27/2021
   tspc = as.POSIXct(ifelse(tsp < as.POSIXct("2021-04-27 11:00:00 EST", origin = "1970-01-01"),
                  tsp %m+% months(1),
                  tsp), origin = "1970-01-01")
    
  #extract year, month, day, hour, and minute from tspc. 
  #Would be tsp object if correction did not need to be applied
    year = strftime(tspc, "%Y")
    month = strftime(tspc, "%m")
    day = strftime(tspc, "%d")
    hour = strftime(tspc, "%H")
    minute = strftime(tspc, "%M")
  
  #combine into single string
    dt = as.numeric(paste0(year, month, day, hour, minute))

        
    #copy files into /IMG folders based on year
    if(year == 2021){
      file.copy(paste(dirs[i], files[j], sep = "//"), my.path$img)
    
      #rename file in /IMG folder to something shorter
      oldname = files[j]
      newname = paste("thf_", dt, ".JPG", sep = "")
      
      oldfile = paste(my.path$img, oldname, sep = "")
      
      if(file.exists(oldfile)){
      file.rename(from = paste0(my.path$img, oldname), to = paste0(my.path$img, newname))
      }
      
      next
      }
  
    
    }
}

  
##########################################
#Draw region of interest (ROI)           #
##########################################

#NOTE: this needs to be done in the R GUI, not in R Studio due to issues with
#image sizing in the R Studio plotting window that interfere with selecting the ROI

#import reference image (this is user defined; you have to manually select the reference image so pick a good one!)
#note that this image must be placed in the REF folder

img = brick("REF/thf_202105131430.JPG")

#plot reference image
plotRGB(img)

#use DrawMULTROI to draw ROI. This example draws one ROI, but it is possible to have
#more than one ROI per image
DrawMULTIROI(path_img_ref = "REF/thf_202105131430.JPG", 
             path_ROIs = "ROI/", 
             nroi = 1, 
             roi.names = "thf_roi", 
             file.type='.JPG')

#use the PrintROI function to print the selected ROI
PrintROI(path_img_ref = 'REF/thf_202105131430.JPG',
         path_ROIs = 'ROI/',
         which = 'all',
         col = palette())

#the load function allows you to load the ROI as needed
thf_roi = load("ROI/roi.data.RData")

##########################################
#Extract Vegetation Indices from ROI     #
##########################################


extractVIs(img.path = 'IMG/', 
           roi.path = 'ROI/', vi.path = 'VI/', roi.name = "thf_roi",
           plot = T, file.type = ".JPG", shift.matrix = NULL,
          date.code = 'yyyymmddHHMM')

#load VI data
load('VI/VI.data.Rdata')

#check that there are the correct number of VIs (should be equal to the number of ROIs)
summary(VI.data)
#check the names within the dataframe
names(VI.data[[1]])

########################################################
#Filter out poor VI data due to bad weather conditions,# 
#low illumination, dirty lenses, etc.                  #
########################################################

#use the autoFilter function to filter out poor data. 
#note that the $ following the VI.data object is to call the correct dataframe
#the autoFilter function automatically produces a diagnostic plot of filtered 
#greenness. The appearance of the this plot can be customized with arguments in the 
#autoFilter function
#output from the function is stored in the filtered.data object, in which values are
#stored as zoo (time series) objects at daily timesteps

filtered.data = autoFilter(VI.data$thf_roi)

####################################################################################
#Fit curve to filtered data to extract key phenological stages from greenness index#
####################################################################################

#there are several ways to extract these phases. Here I have used the method of 
#Klosterman et al. (2014) that identifies four moments in the seasonal trajectory
#"Greenup" is the beginning of growth' "Maturity" is the start of the summer plateau,
#"Senescence" is the beginning of the seasonal decrease, "Dormancy" is the end of the 
#growing season. Note that Klosterman, like other methods, uses a double logistic 
#regression to fit the seasonal trajectory of greenness and identify these moments
#note that the "greenProcess" function produces a plot if plot = T

phases <- greenProcess(filtered.data$max.filtered,
                     'klosterman',
                     'klosterman',
                     plot = TRUE)
summary(phases)

#calculate uncertainty of phenophase estimation by making uncert = T and specifying
#the number of replicates in the uncertainty estimation

phases.ua <- greenProcess(ts = filtered.data$max.filtered,
                             'klosterman',
                             'klosterman',
                             plot = TRUE,
                             uncert = TRUE,
                             nrep = 100)

#extract estimated phenophases from results for greenProcess uncertainty analysis
#and write to folder

thf_2021 = phases.sa$uncertainty.df

write.table(thf_2021, "thf_phases_2021.csv",
            row.names = F, col.names = T, sep = ",")




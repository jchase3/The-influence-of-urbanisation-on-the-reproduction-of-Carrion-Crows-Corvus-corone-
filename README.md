Study title: The influence of urbanisation on the reproduction of carrion crows (Corvus corone)

Abstract: Urbanisation poses an increasing threat to wildlife across the world. The rapid environmental changes associated with urbanisation require that animals alter their behaviour to adapt, resulting in well-documented behavioural differences between urban and nonurban populations. However, there remains uncertainty in which aspects of urbanisation are driving these differences and why specific species and individuals thrive while others struggle. This study uses multiple quantifiable measures of urbanisation (human traffic, soundscape composition, and greenspace) across a fine-scale gradient to assess the effect of anthropogenic pressure on Carrion Crow (Corvus corone) reproductive traits, including productivity (number of fledglings, short-term fledgling survival) and phenology (egg laying date, fledge date, days between lay and fledge). We generally found little relationship between reproduction and urbanisation, with the exception being that nestlings in areas with greater human traffic fledged later in the year. Our findings are in keeping with previous research showing that generalist, highly urban-adaptable species such as Carrion Crows are well adapted to live in a broad range of habitats, although we did not observe the greater reproductive productivity in more urbanized areas noted in other studies of crows and ravens. Critically, these results also show the importance of using multidimensional frameworks and considering multiple factors of human influence when assessing ecosystem impacts, allowing us to acquire targeted information on human-wildlife conflict in a changing world.

Code and package versions:

R version 4.6.1

Libraries:
library(tidyverse) #for dplyr, tidyr, lubridate
library(lme4) #for (G)LM(M)s
library(ggplot2) #for plots
library(MASS) #for BoxCox transformations
library(performance) #for model goodness of fit tests
library(see) #dependency of "performance" (to visualize plots)
library(DHARMa) #for GLMM simulated residuals
library(car) #for Anovas
library(broom.mixed) #to export lme4 summary results
library(broom) #same as above, and to inspect outliers
library(lubridate) #to converts chr to dates and back
library(patchwork) #to combine plots into one big figure

Folder/file overview:


"Crow Reproduction Code for Repository.R": Full code for project (1) data importation and manipulation, (2) models/analysis, (3) plots, and (4) main combined figure.

"Summary Reproduction Data.csv": combined information on reproduction and urbanisation 50m out from each nest. For import into "Crow Reproduction Code for Repository.R" as repro_data.
		Column names and descriptions:
		
		Year - year nest was built
		Nest - territory in which the nest was built (pair of crows). "_2" indicates a second nest within the same year.
		50m NDSI - average NDSI within 50m of nest (see methods)
		50m Human Traffic - average human traffic within 50m of nest (see methods)
		50m Greenspace - average greenspace within 50m of nest (see methods)      
		Nest Completion - date when nest was completed      
    Lay Date - date when first egg was laid in the nest
		Num Fledged - number of chicks fledged from the nest      
		Fledge Success - Y/N whether a nest fledged any young      
		Fledge Date - date when first chick fledged from the nest      
		7-day survival - if fledged, number of chicks that survived to 7 days post-fledge      
		30-day survival - if fledged, number of chicks that survived to 30 days post-fledge      
		Lay to Fledge Days - days between lay of first egg to fledge of first chick     
"Observation Dates.csv": dates of observation sessions. For import into "Crow Reproduction Code for Repository.R" as obs_dates.
		Column names and descriptions:
		
		Year - year of observation
    Type - type/subject of observation (Adult, Young, Fledge)
    Date - date of observation
    Nest - territory in which the nest was built (pair of crows). "_2" indicates a second nest within the same year.

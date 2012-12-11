readMyviewRPT <- function(filename)
{
		#Read this table in
		newRPT <- read.table(filename, header=T)

		#Convert fg_ and an_depar to numeric
		newRPT$fg_depar.body <- as.numeric(as.character(newRPT$fg_depar.body))
		newRPT$an_depar.body <- as.numeric(as.character(newRPT$an_depar.body))
		newRPT$press_rl.body <- as.numeric(as.character(newRPT$press_rl.body))
		newRPT$obsvalue.body <- as.numeric(as.character(newRPT$obsvalue.body))
		newRPT$q_1.radar_body <- as.numeric(as.character(newRPT$q_1.radar_body))
		newRPT$q_2.radar_body <- as.numeric(as.character(newRPT$q_2.radar_body))
		newRPT$q_1dv.radar_body <- as.numeric(as.character(newRPT$q_1dv.radar_body))

		#Convert some variables to factors
		newRPT$statid.hdr <- as.factor(newRPT$statid.hdr)
		newRPT$varno.body <- as.factor(newRPT$varno.body)
		newRPT$elevation.radar_body <- as.factor(newRPT$elevation.radar_body)
		newRPT$flgdyn.radar_body <- as.factor(newRPT$flgdyn.radar_body)
		newRPT$obstype.hdr <- as.factor(newRPT$obstype.hdr)
		newRPT$status.active.body <- as.factor(newRPT$status.active.body)
		newRPT$status.blacklisted.body <- as.factor(newRPT$status.blacklisted.body)
		newRPT$status.passive.body <- as.factor(newRPT$status.passive.body)
		newRPT$status.rejected.body <- as.factor(newRPT$status.rejected.body)
		#newRPT$event1.body <- as.factor(newRPT$event1.body)

		#Add the DTG, interpreted from filename
		dtg_string <- substr(filename, nchar(filename)-9, nchar(filename))
		newRPT$DTG <- as.POSIXct(dtg_string, format="%Y%m%d%H")

		#Return the new data.frame
		newRPT
}

readALLmyviews <- function(directory)
{
 		#Find all matching files in directory
		#files <- list.files(path=directory, pattern='^myview.rpt_[[:digit:]]{10}$')
		files <- list.files(path=directory, pattern='^myview.rpt_.*_?[[:digit:]]{10}$')
		
		newRPTS <- data.frame()
		for( file in files )
		{
				newRPTS <- rbind(newRPTS, readMyviewRPT(paste(directory, file, sep="/")) ) 
		}

		newRPTS
}

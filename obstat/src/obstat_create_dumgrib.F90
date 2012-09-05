PROGRAM obstat_add_grib

! Create dummy obstat grib
! usefull to carry-on the plotting even without data for
! long period
! The program generates a grib file with two messages to allow the indexing

! Initial : 201011  Mohamed DAHOUI

use grib_api

implicit none 

integer :: nbrpts
integer :: igrib, ifile,outfile

integer :: idate, iret, idim1

integer :: satellite=4,sensor=3,stream=0,datadate=20100101

character (len=240)::file_gr=""

character(LEN=15) :: mode=""
character(LEN=4) :: expver="0001"

!-------------------------------------------------------------------------------
! Begin program sat_geo_plot
!-------------------------------------------------------------------------------

 NAMELIST /input/file_gr,datadate,mode,satellite,sensor,stream,mode,expver

 read(*,input)

 if (TRIM(file_gr) == "" ) then
   PRINT*, "No grib file to create. Abort"
   STOP
 endif

 call grib_open_file(ifile,"obstatgrib2",'r')
 call grib_new_from_file(ifile,igrib,iret)
 call grib_open_file(outfile ,file_gr,'w')

! SECTION 0
 call grib_set(igrib,"editionNumber",2)
 call grib_set(igrib,"discipline",0)

! SECTION 1
 call grib_set(igrib,"significanceOfReferenceTime",1)
 call grib_set(igrib,"typeOfProcessedData", 0)

 call grib_set(igrib,"experimentVersionNumber",TRIM(expver))
 call grib_set(igrib,"platform", satellite)
 call grib_set(igrib,"instrument", sensor)
 call grib_set(igrib,"dataStream", stream)
 call grib_set(igrib,"phase",255)
 if (trim(mode)=='gpsro') call grib_set(igrib,"phase",3)
 if (trim(mode)=='gpsroS') call grib_set(igrib,"phase",1)
 if (trim(mode)=='gpsroR') call grib_set(igrib,"phase",2)
 call grib_set(igrib,"dataDate", datadate)

 call grib_set(igrib,"productDefinitionTemplateNumber", 8)
 call grib_set(igrib,'indicatorOfUnitOfTimeRange',1)
 call grib_set(igrib,'lengthOfTimeRange',999)
 call grib_set(igrib,'indicatorOfUnitForTimeIncrement',1)
 call grib_set(igrib,'timeIncrement',999)

 call grib_set(igrib,"dataSelection",2)
 call grib_set(igrib,"dataTime", 0)
 call grib_write(igrib,outfile)

 call grib_set(igrib,"dataSelection",5)
 call grib_set(igrib,"dataTime", 12)
 call grib_write(igrib,outfile)

 call grib_close_file(outfile)
 call grib_release(igrib)

end

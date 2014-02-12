!+ HIRS Level 1C Data Set
!
! Name:  hrs1c.h
!
! Purpose:
!   'INCLUDE' file for common /hrs1chd/   (HIRS level 1C header record)
!                  and common /hrs1cdt/   (HIRS level 1C data record)
!
! Current Code Owner: R.J.Renshaw
!
! History:
! Version    Date     Comment
!
!  1.0      2/2/96  Original code. Conforms to 1C format vn1.7 (R.J.Renshaw)
!  1.1     12/12/96 Updated to 1C format vn1.8
!                   'WMO satellite id' now just NOAA sat id
!                   bit 0 (hrs1c_dataqual) now set if all channels missing
!                   Calibration flagword deleted
!  1.2     10/03/98 1C format vn1.9  - add instrument temperature
!
! Code Description:
!   FORTRAN 77, following AAPP standards
!#########################################################################
! COPYRIGHT        THE CONTENTS OF THIS FILE ARE CROWN COPYRIGHT. THE
!                  SOFTWARE, DATA AND OTHER PROPRIETARY INFORMATION
!                  CONTAINED THEREIN IS SUPPLIED FOR BONAFIDE RESEARCH
!                  PURPOSES. COMMERCIAL OR BUSINESS USE IS NOT PERMITTED
!                  WITHOUT THE WRITTEN AUTHORITY OF THE U.K. MET. OFFICE.
!#########################################################################
!
! Declarations:
!
      PARAMETER (iHnfovs=56,iHnchan=20)
      integer       hrs_1cvnnb     ! HIRS level 1C format version number
         parameter (hrs_1cvnnb = 190)!  - this code is set up for vn no 1.9
      integer       hrs_1cvnyr     ! format version year for 1C HIRS
         parameter (hrs_1cvnyr = 1998)
      integer       hrs_1cvndy     ! format version day for 1C HIRS
         parameter (hrs_1cvndy = 69)  ! = 10th March
      integer       array_size_h1c     ! Length of array
         parameter (array_size_h1c = 1664) !  Length of array
      integer       hrs_1crecl     ! HIRS level 1C file record length
         parameter (hrs_1crecl = array_size_h1c*4)!  - number of bytes
!
!###########################################################################
!
!               HEADER RECORD
!
!###########################################################################
!
      character*3  hrs1c_h_site       !dataset creation site ID
      character*1  hrs1c_h_cfill1     !filler
      character*3  hrs1c_h_1bsite     !creation site for original 1B data
      character*1  hrs1c_h_cfill2     !filler
      integer*4    hrs1c_h_versnb     !level 1c format version number
      integer*4    hrs1c_h_versyr     !level 1c format version year
      integer*4    hrs1c_h_versdy     !level 1c format version day of year
      integer*4    hrs1c_h_hdrcnt     !count of header records in this data set
      integer*4    hrs1c_h_satid      !satellite id (e.g. 14 for NOAA-14)
      integer*4    hrs1c_h_instrument !instrument code
!                                      (5=HIRS; 6=MSU; 10=AMSU-A; 11=AMSU-B)
      integer*4    hrs1c_h_satht      !nominal satellite altitude, km*10
      integer*4    hrs1c_h_period     !nominal orbit period (seconds)
      integer*4    hrs1c_h_startorbit !orbit number (at start of file)
      integer*4    hrs1c_h_startdatayr!start of data set year
      integer*4    hrs1c_h_startdatady!start of data set day of the year
      integer*4    hrs1c_h_startdatatime !start of data set UTC time of day (ms)
      integer*4    hrs1c_h_endorbit   !orbit number (at end of file)
      integer*4    hrs1c_h_enddatayr  !end of data set year
      integer*4    hrs1c_h_enddatady  !end of data set day of the year
      integer*4    hrs1c_h_enddatatime!end of data set UTC time of day (ms)
      integer*4    hrs1c_h_scnlin     !count of scan lines in this data set
      integer*4    hrs1c_h_misscnlin  !count of missing scan lines
      integer*4    hrs1c_h_spare      !spare

! temperature-radiance conversion coefficients
      integer*4    hrs1c_h_tempradcnv(3,iHnchan-1)
!                  order of channels = 1,2,3,4,...,18,19
!                  for nochannel = 1 to 19 :
!                      10^6 x (nochannel central wavenumber)
!                      10^6 x (nochannel constant 1)
!                      10^6 x (nochannel constant 2)
!                  (scaling factor for wavenumber changes to 10^5
!                   for channels 13-19 inclusive)
      integer*4    hrs1c_h_20solfiltirrad
!                  10^6 x (albedo-radiance ch20 solar filtered irradiance,W/m2)
      integer*4    hrs1c_h_20equifiltwidth
!                  10^6 x (albedo-radiance ch 20 equivalent filter width cm^-1)
      integer*4    hrs1c_h_filler(1584)  !filler
!
      integer*4 hrs1c_hd(array_size_h1c)
      equivalence(hrs1c_hd(1),hrs1c_h_site)
      common /hrs1chd/ hrs1c_h_site, hrs1c_h_cfill1, hrs1c_h_1bsite,    &
     & hrs1c_h_cfill2, hrs1c_h_versnb, hrs1c_h_versyr, hrs1c_h_versdy,  &
     & hrs1c_h_hdrcnt, hrs1c_h_satid, hrs1c_h_instrument, hrs1c_h_satht,&
     & hrs1c_h_period, hrs1c_h_startorbit, hrs1c_h_startdatayr,         &
     & hrs1c_h_startdatady, hrs1c_h_startdatatime, hrs1c_h_endorbit,    &
     & hrs1c_h_enddatayr, hrs1c_h_enddatady, hrs1c_h_enddatatime,       &
     & hrs1c_h_scnlin, hrs1c_h_misscnlin, hrs1c_h_spare,                &
     & hrs1c_h_tempradcnv, hrs1c_h_20solfiltirrad,                      &
     & hrs1c_h_20equifiltwidth, hrs1c_h_filler
!
!##############################################################################
!
!               DATA RECORD
!
!##############################################################################
!
      integer*4   hrs1c_scnlin     !scan line number
      integer*4   hrs1c_scnlinyr   !scan line year
      integer*4   hrs1c_scnlindy   !scan line day of year
      integer*4   hrs1c_scnlintime !scan line UTC time of day in milliseconds
      integer*4   hrs1c_mjfrcnt    !major frame count
      integer*4   hrs1c_qualind    !quality indicator bit field

!                 In all of the following, if the bit is on (= is set to 1)
!                 then the statement is true. Otherwise it is false.
!
!                 general
!
!                 bit 31: do not use scan for product generation
!                 bit 30: time sequence error detected with this scan
!                 bit 29: data gap precedes this scan
!                 bit 28: no calibration
!                 bit 27: no earth location
!                 bit 26: first good time following a clock update
!                 bit 25: instrument status changed with this scan
!                 bit 24-0: spare  <zero fill>
!
      integer*4   hrs1c_scanqual   !scan line quality flags
!                 time problem code
!                 (all bits off implies the scan time is as expected)
!                 bit 31-24: spare   <zero fill>
!                 bit 23: time field is bad but can probably be inferred
!                         from the previous good time
!                 bit 22: time field is bad and can't be inferred
!                         from the previous good time
!                 bit 21: this record starts a sequence that is inconsistent
!                         with previous times (i.e., there is a time
!                         discontinuity). This may or may not be associated
!                         with a spacecraft clock update. (see bit 26 above)
!                 bit 20: start of a sequence that apparently repeats scan
!                         times that have been previously accepted.
!                 bits 19-16: spare
!
!                 calibration problem code
!
!                 (all bits set to 0 indicates normal calibration)
!                  bit 15: scan line was not calibrated because of bad time
!                  bit 14: scan line was calibrated using fewer than the
!                          preferred number of scan lines because of
!                          proximity to start or end of data set or
!                          to a data gap.
!                  bit 13: scan line was not calibrated because of bad or
!                          insufficient PRT data
!                  bit 12: scan line was calibrated but with marginal PRT data
!                  bit 11: some uncalibrated channels of this scan.
!                          See channel indicators.
!                  bit 10: uncalibrated due to instrument mode
!                  bits 9 and 8: spare
!
!                  Earth location problem code
!
!                  (all bits set to 0 implies the Earth location was normal)
!                  bit 7: not Earth located because of bad time
!                  bit 6: Earth location questionable because of questionable
!                         time code (see time problem flags above)
!                  bit 5: Earth location questionable. Only marginal agreement
!                         with reasonableness check.
!                  bit 4: Earth location questionable. Fails reasonableness
!                         check
!                  bit 3-0: spare
!
      integer*4   hrs1c_chanqual(iHnchan)  !quality flag for each channel
!                 with the channels in the order 1,2,3,..,20.
!                 (all bits off implies a good calibration)
!                      bit 31-6: spare
!                      bit  5-0: TBD (to be defined)
      integer*4   hrs1c_instrtemp         !HIRS baseplate temperature (K*100)

      integer*4   hrs1c_spare1(2)         !spare

      integer*4   hrs1c_latlon(2,iHnfovs)!lat/lon in degrees for Hnfovs
!                     first   : 10^4 x (latitude)
!                     second  : 10^4 x (longitude)
      integer*4   hrs1c_angles(4,iHnfovs) !scan angles for Hnfovs
!                     first:    10^2 x (local zenith angle)
!                     second:   10^2 x (local azimuth angle)
!                     third:    10^2 x (solar zenith angle)
!                     fourth:   10^2 x (solar azimuth angle)
      integer*4   hrs1c_scalti !sat altitude above reference ellipsoid, km*10
      integer*4   hrs1c_spare2(2)             !spare

      integer*4   hrs1c_btemps(iHnchan,iHnfovs) !BT data for Hnfovs
!                     10^2 x scene brightness temperature (K) for channels 1-19
!                     10^2 x radiance Wm-2sr-1(cm-1)-1 for channel 20

      integer*4   hrs1c_dataqual(iHnfovs)
!                 quality control word for the data in each field of view:
!                  (all bits off implies acceptable data)
!                  bit 31: spare   <zero fill>
!                  bit 30: set if secondary calibration used
!                  bit 29-21: spare   <zero fill>
!                  bit 20-1: bit n set to 1 if brightness temperature in
!                            channel n is physically unreasonable or has
!                            not been calculated due to calibration
!                            problems.
!                  bit 0:    set if all channels missing

      integer*4   hrs1c_filler(119)           !filler

      integer*4 hrs1c_dt(array_size_h1c)
      equivalence(hrs1c_dt(1),hrs1c_scnlin)
      common /hrs1cdt/ hrs1c_scnlin, hrs1c_scnlinyr, hrs1c_scnlindy,    &
     & hrs1c_scnlintime, hrs1c_mjfrcnt, hrs1c_qualind, hrs1c_scanqual,  &
     & hrs1c_chanqual, hrs1c_instrtemp, hrs1c_spare1,hrs1c_latlon,      &
     & hrs1c_angles, hrs1c_scalti, hrs1c_spare2, hrs1c_btemps,          &
     & hrs1c_dataqual, hrs1c_filler
!-

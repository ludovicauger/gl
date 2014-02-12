!+ AMSU-A Level 1C Data Set
!
! Name:  ama1c.h
!
! Purpose:
!   'INCLUDE' file for common /ama1chd/   (AMSU-A level 1C header record)
!                  and common /ama1cdt/   (AMSU-A level 1C data record)
!
! Current Code Owner: R.J.Renshaw
!
! History:
! Version    Date     Comment
!
!  1.0      2/2/96  Original code. Conforms to 1C format vn1.7 (R.J.Renshaw)
!  1.1     12/12/96 Updated to 1C format vn1.8
!                   'WMO satellite id' now just NOAA sat id
!                   bit 0 (ama1c_dataqual) now set if all channels missing
!                   Calibration flagword deleted
!  1.2     10/03/98 1C format vn1.9  - add instrument temperature & solar angles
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
      PARAMETER (iAnchan=15,iAnfovs=30)
      integer       ama_1cvnnb     ! AMSU-A level 1C format version number
         parameter (ama_1cvnnb = 190)!  - this code is set up for vn no 1.9
      integer       ama_1cvnyr     ! format version year for 1C AMSU-A
         parameter (ama_1cvnyr = 1998)
      integer       ama_1cvndy     ! format version day for 1C AMSU-A
         parameter (ama_1cvndy = 69)  ! = 10th March
      integer       array_size_aa1c     ! Length of array
          parameter (array_size_aa1c = 768) !  Length of array
      integer       ama_1crecl     ! AMSU-A level 1C file record length
         parameter (ama_1crecl = array_size_aa1c*4)!  - number of bytes
!
!###########################################################################
!
!               HEADER RECORD
!
!###########################################################################
!
      character*3  ama1c_h_site       !dataset creation site ID
      character*1  ama1c_h_cfill1     !filler
      character*3  ama1c_h_1bsite     !creation site for original 1B data
      character*1  ama1c_h_cfill2     !filler
      integer*4    ama1c_h_versnb     !level 1c format version number
      integer*4    ama1c_h_versyr     !level 1c format version year
      integer*4    ama1c_h_versdy     !level 1c format version day of year
      integer*4    ama1c_h_hdrcnt     !count of header records in this data set
      integer*4    ama1c_h_satid      !satellite id (e.g. 14 for NOAA-14)
      integer*4    ama1c_h_instrument !instrument code
!                                      (5=HIRS; 6=MSU; 10=AMSU-A; 11=AMSU-B)
      integer*4    ama1c_h_satht      !nominal satellite altitude, km*10
      integer*4    ama1c_h_period     !nominal orbit period (seconds)
      integer*4    ama1c_h_startorbit !orbit number (at start of file)
      integer*4    ama1c_h_startdatayr!start of data set year
      integer*4    ama1c_h_startdatady!start of data set day of the year
      integer*4    ama1c_h_startdatatime !start of data set UTC time of day (ms)
      integer*4    ama1c_h_endorbit   !orbit number (at end of file)
      integer*4    ama1c_h_enddatayr  !end of data set year
      integer*4    ama1c_h_enddatady  !end of data set day of the year
      integer*4    ama1c_h_enddatatime!end of data set UTC time of day (ms)
      integer*4    ama1c_h_scnlin     !count of scan lines in this data set
      integer*4    ama1c_h_misscnlin  !count of missing scan lines
      integer*4    ama1c_h_vnantennacorr  !version number, antenna corrections
      integer*4    ama1c_h_spare      !spare

! temperature-radiance conversion coefficients
      integer*4    ama1c_h_tempradcnv(3,iAnchan)
!                  order of channels = 1,2,3,4,...,15
!                  for nochannel = 1 to 15 :
!                      10^6 x (nochannel central wavenumber)
!                      10^6 x (nochannel constant 1)
!                      10^6 x (nochannel constant 2)
      integer*4    ama1c_h_filler(701)  !filler
!
      integer*4 ama1c_hd(array_size_aa1c)
      equivalence(ama1c_hd(1),ama1c_h_site)
      common /ama1chd/ ama1c_h_site, ama1c_h_cfill1, ama1c_h_1bsite,    &
     & ama1c_h_cfill2, ama1c_h_versnb, ama1c_h_versyr, ama1c_h_versdy,  &
     & ama1c_h_hdrcnt, ama1c_h_satid, ama1c_h_instrument, ama1c_h_satht,&
     & ama1c_h_period, ama1c_h_startorbit, ama1c_h_startdatayr,         &
     & ama1c_h_startdatady, ama1c_h_startdatatime, ama1c_h_endorbit,    &
     & ama1c_h_enddatayr, ama1c_h_enddatady, ama1c_h_enddatatime,       &
     & ama1c_h_scnlin, ama1c_h_misscnlin, ama1c_h_vnantennacorr,        &
     & ama1c_h_spare, ama1c_h_tempradcnv, ama1c_h_filler
!
!##############################################################################
!
!               DATA RECORD
!
!##############################################################################
!
      integer*4   ama1c_scnlin     !scan line number
      integer*4   ama1c_scnlinyr   !scan line year
      integer*4   ama1c_scnlindy   !scan line day of year
      integer*4   ama1c_scnlintime !scan line UTC time of day in milliseconds
      integer*4   ama1c_qualind    !quality indicator bit field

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
      integer*4   ama1c_scanqual   !scan line quality flags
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
!                  bit 3: Earth location questionable because of antenna
!                         position check [rs060794.doc & rs062094.do1]
!                  bit 2-0: spare
!
      integer*4   ama1c_chanqual(iAnchan)  !quality flag for each channel
!                 with the channels in the order 1,2,3,..,15.
!                 (all bits off implies a good calibration)
!                      bit 31-6: spare
!                      bit 5:    No good blackbody counts for scan line
!                      bit 4:    No good space view counts for scan line
!                      bit 3:    No good PRTs for this line
!                      bit 2:    Some bad blackbody view counts for this line
!                      bit 1:    Some bad space view counts for this line
!                      bit 0:    Some bad PRT temps on this line
      integer*4   ama1c_instrtemp1            !AMSU-A1 RF shelf temp (K*100)
      integer*4   ama1c_instrtemp2            !AMSU-A2 RF shelf temp (K*100)

      integer*4   ama1c_spare1(2)             !spare

      integer*4   ama1c_latlon(2,iAnfovs)!lat/lon in degrees for Anfovs
!                     first   : 10^4 x (latitude)
!                     second  : 10^4 x (longitude)
      integer*4   ama1c_angles(4,iAnfovs) !scan angles for Anfovs
!                     first:    10^2 x (local zenith angle)
!                     second:   10^2 x (local azimuth angle)
!                     third:    10^2 x (solar zenith angle)
!                     fourth:   10^2 x (solar azimuth angle)
      integer*4   ama1c_scalti !sat altitude above reference ellipsoid, km*10
      integer*4   ama1c_spare2(2)             !spare

      integer*4   ama1c_btemps(iAnchan,iAnfovs) !BT data for Anfovs
!                     10^2 x scene brightness temperature (K), channels 1-15

      integer*4   ama1c_dataqual(iAnfovs)
!                 quality control word for the data in each field of view:
!                  (all bits off implies acceptable data)
!                  bit 31: spare   <zero fill>
!                  bit 30: set if secondary calibration used
!                  bit 29-16: spare   <zero fill>
!                  bit 15-1: bit n set to 1 if brightness temperature in
!                            channel n is physically unreasonable or has
!                            not been calculated due to calibration
!                            problems.
!                  bit 0:    set if all channels missing

      integer*4   ama1c_filler(80)            !filler

      integer*4 ama1c_dt(array_size_aa1c)
      equivalence(ama1c_dt(1),ama1c_scnlin)
      common /ama1cdt/ ama1c_scnlin, ama1c_scnlinyr, ama1c_scnlindy,    &
     & ama1c_scnlintime, ama1c_qualind, ama1c_scanqual,                 &
     & ama1c_chanqual, ama1c_instrtemp1, ama1c_instrtemp2,              &
     & ama1c_spare1, ama1c_latlon, ama1c_angles,                        &
     & ama1c_scalti, ama1c_spare2, ama1c_btemps, ama1c_dataqual,        &
     & ama1c_filler
!-

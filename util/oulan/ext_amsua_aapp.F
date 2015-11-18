      SUBROUTINE EXT_AMSUA_AAPP(SATID,IDATE,IS,NLINE,IVNMA,ZPOBA,ZPRLA, &
     &           ZVARA,ZLATA,ZLONA,tovs,errStatus)  !,MINLAT,MAXLAT,MINLON,MAXLON


!/* AMSU-A level 1C header/data common blocks */
#include "ama1c.h"

       External ConvDay

!

      INTEGER Year                ! year, e.g. 1995
      INTEGER YrDay               ! day of the year (1-366)
!
!
      INTEGER Month               ! month (1-12 or 0 on error)
      INTEGER Day                 ! day of the month
      INTEGER       hours
      REAL          seconds
      INTEGER       iseconds

      INTEGER       idate(6)
      PARAMETER ( JP_NBX_PAR = 20 , MAXSCL = 2000 )
      PARAMETER ( RABSO = 1.70000E+38 , NABSI = 999999 )
      INTEGER   IVNMA(MAXSCL,iANFOVS,JP_NBX_PAR)
      REAL      ZPOBA(MAXSCL,iANFOVS,JP_NBX_PAR),ZPRLA(MAXSCL,          &
     &          iANFOVS,JP_NBX_PAR),                                    &
     &          ZVARA(MAXSCL,iANFOVS,JP_NBX_PAR)
      REAL      ZLATA(MAXSCL,iANFOVS),ZLONA(MAXSCL,iANFOVS)
      INTEGER   iob,IOBTOT
      INTEGER   SATID(MAXSCL)
      INTEGER   iline, ifov
      INTEGER   IS
      CHARACTER*7 tovs

!      DOUBLE PRECISION MINLAT,MAXLAT,MINLON,MAXLON

      integer errStatus

       OPEN ( UNIT=12,FILE=tovs, STATUS="OLD", FORM="UNFORMATTED",      &
     &    ACCESS="DIRECT", RECL=3072, IOSTAT=errStatus)


        write(*,*) 'FILE=',tovs
       if(errStatus.eq.0) then

       iii=errStatus
      write(*,*) '!!!! READING 1C AMSU-A DATA !!!!!!!!!!!!!!!'
      read(12,rec=1) ama1c_hd

!       write(123,*) ama1c_h_site, ama1c_h_cfill1, ama1c_h_1bsite,       &
!     & ama1c_h_cfill2, ama1c_h_versnb, ama1c_h_versyr, ama1c_h_versdy,  &
!     & ama1c_h_hdrcnt, ama1c_h_satid, ama1c_h_instrument, ama1c_h_satht,&
!     & ama1c_h_period, ama1c_h_startorbit, ama1c_h_startdatayr,         &
!     & ama1c_h_startdatady, ama1c_h_startdatatime, ama1c_h_endorbit,    &
!     & ama1c_h_enddatayr, ama1c_h_enddatady, ama1c_h_enddatatime,       &
!     & ama1c_h_scnlin, ama1c_h_misscnlin, ama1c_h_vnantennacorr,        &
!     & ama1c_h_spare, ama1c_h_tempradcnv, ama1c_h_filler
!       write(*,*) 'rrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrr'

       nline = ama1c_h_scnlin - ama1c_h_misscnlin
       write(*,*) ' number of line = ', nline

      !
      !=================================================
      ! Computation of the end of the observation time
      !=================================================
      !
      year = ama1c_h_startdatayr
      yrday = ama1c_h_startdatady
!      write(*,*) ama1c_h_startdatayr,ama1c_h_startdatady
      CALL ConvDay (year, yrday, month, day )
      seconds = REAL(ama1c_h_enddatatime) * 0.001    ! original in millisecs
      hours = INT(seconds) / 3600
      seconds = seconds - REAL(hours*3600)
      minutes = INT(seconds) / 60
      seconds = seconds - REAL(minutes*60)
      iseconds= INT(seconds)

      idate(1) = year
      idate(2) = month
      idate(3) = day
      idate(4) = hours
      idate(5) = minutes
      idate(6) = iseconds

      iob = 0
      do iline = 1 , nline
        do ifov = 1 , iANFOVS
           do ich = 1 , iAnchan
             IVNMA(iline+IS,ifov,3+ich) = 999999
             ZPOBA(iline+IS,ifov,3+ich) = 999999.
             ZPRLA(iline+IS,ifov,3+ich) = 999999.
             ZVARA(iline+IS,ifov,3+ich) = 999999.
           end do
        end do
      end do
      do  iline = 1 , nline

      read(12,rec=iline+1) ama1c_dt

      !write(*,*)'  ama1c_h_satid = ',ama1c_h_satid
      if(ama1c_h_satid .eq. 15) then
         SATID(iline+IS) = 206
      elseif(ama1c_h_satid .eq. 16) then
         SATID(iline+IS) = 207
      elseif(ama1c_h_satid .eq. 17) then
         SATID(iline+IS) = 208
      elseif(ama1c_h_satid .eq. 18) then
         SATID(iline+IS) = 209
      else
         write(*,*) '  EXT_AMSUA_AAPP !!!!!!!!!!!'
         write(*,*) 'YOU TRY TO PROCESS NEW SATELLITE !!!!'
         write(*,*) 'PROCESSING is STOPPED !!!!!!!!!!!!!!!'
         write(*,*) 'SATID(',iline+IS,')= ', ama1c_h_satid
         SATID(iline+IS) = NABSI
         RETURN
      end if
!      write(29,*) SATID
       if (SATID(iline+IS) .eq. 208) then
       write(123,*) ama1c_scnlin, ama1c_scnlinyr, ama1c_scnlindy,       &
     & ama1c_scnlintime, ama1c_qualind, ama1c_scanqual,                 &
     & ama1c_chanqual, ama1c_instrtemp1, ama1c_instrtemp2,              &
     & ama1c_spare1, ama1c_latlon, ama1c_angles,                        &
     & ama1c_scalti, ama1c_spare2,' BTTTT', ama1c_btemps, ama1c_dataqual,&
     & ama1c_filler
       end if

         do ifov = 1 , iANFOVS

           IVNMA(iline+IS,ifov,1) = 200                               ! NVNUMB(59)
           ZPOBA(iline+IS,ifov,1) = 3.0                               ! NCMSSIA
           ZPRLA(iline+IS,ifov,1) = FLOAT(ama1c_scnlin)               ! NCMSCLA
           ZVARA(iline+IS,ifov,1) = FLOAT(ifov)                       ! NCMFOVA

           IVNMA(iline+IS,ifov,2) = 200                               ! NVNUMB(59)
           ZPOBA(iline+IS,ifov,2) = FLOAT(ama1c_h_satht*100)          ! NCMSTHA
           ZPRLA(iline+IS,ifov,2) = FLOAT(ama1c_angles(1,ifov))*0.01  ! NCMSAZA
           ZVARA(iline+IS,ifov,2) = FLOAT(ama1c_angles(2,ifov))*0.01  ! NCMSABA

           IVNMA(iline+IS,ifov,3) = 200                               ! NVNUMB(59)
           ZPOBA(iline+IS,ifov,3) = FLOAT(ama1c_angles(3,ifov))*0.01  ! NCMSOZA
           ZPRLA(iline+IS,ifov,3) = FLOAT(ama1c_angles(4,ifov))*0.01  ! NCMSOBA
           ZVARA(iline+IS,ifov,3) = RABSO

           ZLATA(iline+IS,ifov)    = FLOAT(ama1c_latlon(1,ifov))*0.0001
           ZLONA(iline+IS,ifov)    = FLOAT(ama1c_latlon(2,ifov))*0.0001

           do ich = 1 , iAnchan

             IVNMA(iline+IS,ifov,3+ich) = 119                          ! NVNUMB(50)
             ZPOBA(iline+IS,ifov,3+ich) = FLOAT(ich)                   ! Channel number
             ZPRLA(iline+IS,ifov,3+ich) = RABSO
             if(ama1c_btemps(ich,ifov).ne.-999999)  then
               ZVARA(iline+IS,ifov,3+ich) =                             &
     &         FLOAT(ama1c_btemps(ich,ifov))/100. ! value of the Tb
             else
               ZVARA(iline+IS,ifov,3+ich) =                             &
     &        -FLOAT(ama1c_btemps(ich,ifov))
             end if
             !!!!!!!!!!!
             !ideiglenes valtoztatas !!
             !!!!!!!!!!!
             !if(ama1c_h_satid .eq. 16 .and. (ich .eq.9 .or. ich .eq. 10)) then
             !  ZVARA(iline+IS,ifov,3+ich) = 999999.
             !end if
           end do
           iob = iob + 1
         end do

       end do

       IOBTOT = iob

      close(12)

      ! END OF DATA READING !!!!!!!!!!!!!!!!!!
       write(*,*) 'END OF DATA READING !!!!!!!!!!!!!!!!!!'
       write(*,*) 'nombre total d observation  =  ', IOBTOT
       errStatus = iii

       else
          write(*,*) ' '
          write(*,*) ' '
          write(*,*) ' in EXT_AMSUA_AAPP input file',tovs
          write(*,*) '                  DOES NOT EXIT '
          write(*,*) ' '
          write(*,*) ' '
       end if
      !write(30,*) 'IS =',IS
      RETURN
      END

!=======================================
!====================================================
!+  Convert day of year to month/day
!
      SUBROUTINE ConvDay (Year, YrDay, Month, Day )
      IMPLICIT NONE
!-----------------------------------------
! identification variable for "what"
      character*62 sccsid
!
      data sccsid                                                       &
     &/'@(#) convday.F version 1.1 on 3/24/98'/
!
!
! Description:
!   Convert day of year to month/day
!
! Method:
!   Count up the days of the months until we get past YrDay.
!   If year is divisible by 4, it is a leap year,
!   unless it is divisible by 100, excepting when it is
!   divisible by 400 !
!   If YrDay is greater than one year, then Month=0 is returned.
!
! Current Code Owner: R.J.Renshaw
!
! History:
! Version    Date     Comment
!
!  1.0      27/11/96  Original code. (R.J.Renshaw)
!
! Code Description:
!   FORTRAN 77, following AAPP standards
!
! Declarations:
!
! Subroutine arguments
!
!   Scalar arguments with intent(In):
      INTEGER Year                ! year, e.g. 1995
      INTEGER YrDay               ! day of the year (1-366)
!
!   Scalar arguments with intent(Out):
      INTEGER Month               ! month (1-12 or 0 on error)
      INTEGER Day                 ! day of the month
!
!   Local scalars
      INTEGER ndays               ! count up the days through each month
      INTEGER yrdays              ! number of days in the year
!
!   Local arrays
      INTEGER Mdays(12)           ! number of days in each month
      DATA Mdays / 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 /
!
!- End of header


! 1.  Is this a leap year ?
!     -- ---- - ---- ----

      yrdays = 365   ! number of days in year
      Mdays(2) = 28  ! not a leap year, unless..
      IF ( MOD(Year,4).EQ.0 ) THEN

         IF (MOD(Year,100).NE.0 .OR. MOD(Year,400).EQ.0) THEN
            yrdays = 366
            Mdays(2) = 29   ! leap year
         ENDIF

      ENDIF


! 2.  Count the months
!     ----- --- ------

      Month = 0
      Day = 0
      IF ( YrDay.LE.yrdays ) THEN    ! valid year day

         ndays = 0
         DO WHILE ( ndays.LT.YrDay )
            Month = Month + 1
            ndays = ndays + Mdays(Month)
         ENDDO  ! WHILE

         Day = YrDay - (ndays-Mdays(Month))

      ENDIF


      RETURN
      END


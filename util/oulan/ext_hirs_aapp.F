      SUBROUTINE EXT_HIRS_AAPP(SATID,IDATE,IS,NLINE,IVNMA,ZPOBA,ZPRLA,  &
     &           ZVARA,ZLATA,ZLONA,tovs,errStatus)  !,MINLAT,MAXLAT,MINLON,MAXLON

!

!/* AMSU-A level 1C header/data common blocks */
#include "hrs1c.h"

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
      PARAMETER ( JP_NBX_PAR = 25 , MAXSCL = 600 )
      PARAMETER ( RABSO = 1.70000E+38 , NABSI = 999999 )
      INTEGER   IVNMA(MAXSCL,iHNFOVS,JP_NBX_PAR)
      REAL      ZPOBA(MAXSCL,iHNFOVS,JP_NBX_PAR),ZPRLA(MAXSCL,          &
     &          iHNFOVS,JP_NBX_PAR),                                    &
     &          ZVARA(MAXSCL,iHNFOVS,JP_NBX_PAR)
      REAL      ZLATA(MAXSCL,iHNFOVS),ZLONA(MAXSCL,iHNFOVS)
      INTEGER   iob,IOBTOT
      INTEGER   SATID(MAXSCL)
      INTEGER   iline, ifov
      CHARACTER*5 tovs
!      DOUBLE PRECISION MINLAT,MAXLAT,MINLON,MAXLON

      integer errStatus
      INTEGER IS

      WRITE(*,*) 'FILE=',tovs

      OPEN ( UNIT=22,FILE=tovs, STATUS="OLD", FORM="UNFORMATTED",       &
     &   ACCESS="DIRECT", RECL=1664*4, IOSTAT=errStatus)

       if(errStatus.ne.0) then
          write(*,*) ' '
          write(*,*) ' '
          write(*,*) ' Problem in EXT_HIRS_AAPP  input file',tovs
          write(*,*) ' '
          write(*,*) ' '
       end if
      iii=errStatus
      write(*,*) '!!!! READING 1C HIRS DATA !!!!!!!!!!!!!!!'
      read(22,rec=1) hrs1c_hd

!       write(23,*) hrs1c_h_site, hrs1c_h_cfill1, hrs1c_h_1bsite,        &
!     & hrs1c_h_cfill2, hrs1c_h_versnb, hrs1c_h_versyr, hrs1c_h_versdy,  &
!     & hrs1c_h_hdrcnt, hrs1c_h_satid, hrs1c_h_instrument, hrs1c_h_satht,&
!     & hrs1c_h_period, hrs1c_h_startorbit, hrs1c_h_startdatayr,         &
!     & hrs1c_h_startdatady, hrs1c_h_startdatatime, hrs1c_h_endorbit,    &
!     & hrs1c_h_enddatayr, hrs1c_h_enddatady, hrs1c_h_enddatatime,       &
!     & hrs1c_h_scnlin, hrs1c_h_misscnlin, hrs1c_h_spare,                &
!     & hrs1c_h_tempradcnv, hrs1c_h_20solfiltirrad,                      &
!     & hrs1c_h_20equifiltwidth, hrs1c_h_filler

       nline = hrs1c_h_scnlin - hrs1c_h_misscnlin
       write(*,*) ' number of line = ', nline

      !
      !=================================================
      ! Computation of the end of the observation time
      !=================================================
      !
      year = hrs1c_h_startdatayr
      yrday = hrs1c_h_startdatady
!      write(*,*) hrs1c_h_startdatayr,hrs1c_h_startdatady
      CALL ConvDay (year, yrday, month, day )
      seconds = REAL(hrs1c_h_enddatatime) * 0.001    ! original in millisecs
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
        do ifov = 1 , iHNFOVS
           do ich = 1 , iHnchan
             IVNMA(iline+IS,ifov,3+ich) = 999999
             ZPOBA(iline+IS,ifov,3+ich) = 999999.
             ZPRLA(iline+IS,ifov,3+ich) = 999999.
             ZVARA(iline+IS,ifov,3+ich) = 999999.
           end do
        end do
      end do
      do  iline = 1 , nline

      read(22,rec=iline+1) hrs1c_dt

      if(hrs1c_h_satid .eq. 15) then
         SATID(iline+IS) = 206
      elseif(hrs1c_h_satid .eq. 16) then
         SATID(iline+IS) = 207
      else
         write(*,*) '  EXT_AMSUA_AAPP !!!!!!!!!!!'
         write(*,*) 'YOU TRY TO PROCESS NEW SATELLITE !!!!'
         write(*,*) 'PROCESSING is STOPPED !!!!!!!!!!!!!!!'
         SATID(iline+IS) = NABSI
         RETURN
      end if
!       write(*,*) hrs1c_scnlin, hrs1c_scnlinyr, hrs1c_scnlindy,         &
!     & hrs1c_scnlintime, hrs1c_qualind, hrs1c_scanqual,                 &
!     & hrs1c_chanqual, hrs1c_instrtemp1, hrs1c_instrtemp2,              &
!     & hrs1c_spare1, hrs1c_latlon, hrs1c_angles,                        &
!     & hrs1c_scalti, hrs1c_spare2,' BTTTT', hrs1c_btemps, hrs1c_dataqual,&
!     & hrs1c_filler
!          write(*,*)  iline, iHNFOVS

         do ifov = 1 , iHNFOVS

           IVNMA(iline+IS,ifov,1) = 200                          ! NVNUMB(59)
           ZPOBA(iline+IS,ifov,1) = 0.0                          ! NCMSSIA
           ZPRLA(iline+IS,ifov,1) = FLOAT(hrs1c_scnlin)          ! NCMSCLA
           ZVARA(iline+IS,ifov,1) = FLOAT(ifov)                  ! NCMFOVA

           IVNMA(iline+IS,ifov,2) = 200                          ! NVNUMB(59)
           ZPOBA(iline+IS,ifov,2) = FLOAT(hrs1c_h_satht*100)     ! NCMSTHA
           ZPRLA(iline+IS,ifov,2) = FLOAT(hrs1c_angles(1,ifov))*0.01  ! NCMSAZA
           ZVARA(iline+IS,ifov,2) = FLOAT(hrs1c_angles(2,ifov))*0.01  ! NCMSABA

           IVNMA(iline+IS,ifov,3) = 200                          ! NVNUMB(59)
           ZPOBA(iline+IS,ifov,3) = FLOAT(hrs1c_angles(3,ifov))*0.01  ! NCMSOZA
           ZPRLA(iline+IS,ifov,3) = FLOAT(hrs1c_angles(4,ifov))*0.01  ! NCMSOBA
           ZVARA(iline+IS,ifov,3) = RABSO

           ZLATA(iline+IS,ifov)    = FLOAT(hrs1c_latlon(1,ifov))*0.0001
           ZLONA(iline+IS,ifov)    = FLOAT(hrs1c_latlon(2,ifov))*0.0001

           do ich = 1 , iHnchan

             IVNMA(iline+IS,ifov,3+ich) = 119                           ! NVNUMB(50)
             ZPOBA(iline+IS,ifov,3+ich) = FLOAT(ich)                    ! Channel number
             ZPRLA(iline+IS,ifov,3+ich) = RABSO
             if(hrs1c_btemps(ich,ifov).ne.-999999) then
                ZVARA(iline+IS,ifov,3+ich) =                            &
     &          FLOAT(hrs1c_btemps(ich,ifov))/100. ! value of the Tb
             else
                ZVARA(iline+IS,ifov,3+ich) =                            &
     &         -FLOAT(hrs1c_btemps(ich,ifov))
             end if

           end do
           iob = iob + 1
         end do

       end do

       IOBTOT = iob

      close(22)

      ! END OF DATA READING !!!!!!!!!!!!!!!!!!
       write(*,*) 'END OF DATA READING !!!!!!!!!!!!!!!!!!'
       write(*,*) 'nombre total d observation  =  ', IOBTOT
       errStatus = iii
      RETURN
      END

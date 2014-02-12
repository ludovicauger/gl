      SUBROUTINE EXT_AMSUB_AAPP(SATID,IDATE,IS,NLINE,IVNMA,ZPOBA,ZPRLA, &
     &           ZVARA,ZLATA,ZLONA,tovs,errStatus)  !,MINLAT,MAXLAT,MINLON,MAXLON



!/* AMSU-B level 1C header/data common blocks */
#include "amb1c.h"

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
      PARAMETER ( JP_NBX_PAR = 20 , MAXSCL = 4000 )
      PARAMETER ( RABSO = 1.70000E+38 , NABSI = 999999 )
      INTEGER   IVNMA(MAXSCL,iBNFOVS,JP_NBX_PAR)
      REAL      ZPOBA(MAXSCL,iBNFOVS,JP_NBX_PAR),ZPRLA(MAXSCL,          &
     &          iBNFOVS,JP_NBX_PAR),                                    &
     &          ZVARA(MAXSCL,iBNFOVS,JP_NBX_PAR)
      REAL      ZLATA(MAXSCL,iBNFOVS),ZLONA(MAXSCL,iBNFOVS)
      INTEGER   iob,IOBTOT
      INTEGER   SATID(MAXSCL)
      INTEGER   iline, ifov, il, ifova
      INTEGER   IS
      CHARACTER*7 tovs

!      DOUBLE PRECISION MINLAT,MAXLAT,MINLON,MAXLON

      integer errStatus

       OPEN ( UNIT=22,FILE=tovs, STATUS="OLD", FORM="UNFORMATTED",      &
     &    ACCESS="DIRECT", RECL=1152*4, IOSTAT=errStatus)


        write(*,*) 'FILE=',tovs
       if(errStatus.eq.0) then

       iii=errStatus
      write(*,*) '!!!! READING 1C AMSU-B DATA !!!!!!!!!!!!!!!'
      read(22,rec=1) amb1c_hd

!       write(123,*) amb1c_h_site, amb1c_h_cfill1, amb1c_h_1bsite,       &
!     & amb1c_h_cfill2, amb1c_h_versnb, amb1c_h_versyr, amb1c_h_versdy,  &
!     & amb1c_h_hdrcnt, amb1c_h_satid, amb1c_h_instrument, amb1c_h_satht,&
!     & amb1c_h_period, amb1c_h_startorbit, amb1c_h_startdatayr,         &
!     & amb1c_h_startdatady, amb1c_h_startdatatime, amb1c_h_endorbit,    &
!     & amb1c_h_enddatayr, amb1c_h_enddatady, amb1c_h_enddatatime,       &
!     & amb1c_h_scnlin, amb1c_h_misscnlin, amb1c_h_vnantennacorr,        &
!     & amb1c_h_spare, amb1c_h_tempradcnv, amb1c_h_filler

!       write(*,*) 'rrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrrr'

       nline = amb1c_h_scnlin - amb1c_h_misscnlin
       write(*,*) ' number of line = ', nline

      !
      !=================================================
      ! Computation of the end of the observation time
      !=================================================
      !
      year = amb1c_h_startdatayr
      yrday = amb1c_h_startdatady
      !write(99,*) amb1c_h_startdatayr,amb1c_h_startdatady
      CALL ConvDay (year, yrday, month, day )
      seconds = REAL(amb1c_h_enddatatime) * 0.001    ! original in millisecs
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
      il=1
      do iline = 1 , nline , 3
        ifova=1
        do ifov = 1 , iBNFOVS , 3
           do ich = 1 , iBnchan
             IVNMA(il+IS,ifova,3+ich) = 999999
             ZPOBA(il+IS,ifova,3+ich) = 999999.
             ZPRLA(il+IS,ifova,3+ich) = 999999.
             ZVARA(il+IS,ifova,3+ich) = 999999.
           end do
           ifova = ifova + 1
        end do
        il = il + 1
      end do
      write(*,*) 'il = ',il,' ifova = ',ifova
      il=1
      do  iline = 1 , nline , 3

      read(22,rec=iline+1) amb1c_dt

!      write(20,*)'  amb1c_h_satid = ',amb1c_h_satid
      if(amb1c_h_satid .eq. 15) then
         SATID(il+IS) = 206
      elseif(amb1c_h_satid .eq. 16) then
         SATID(il+IS) = 207
      elseif(amb1c_h_satid .eq. 17) then
         SATID(il+IS) = 208
      elseif(amb1c_h_satid .eq. 18) then
         SATID(il+IS) = 209
      else
         write(*,*) '  EXT_AMSUA_AAPP !!!!!!!!!!!'
         write(*,*) 'YOU TRY TO PROCESS NEW SATELLITE !!!!'
         write(*,*) 'PROCESSING is STOPPED !!!!!!!!!!!!!!!'
         SATID(il+IS) = NABSI
         RETURN
      end if
!      write(29,*) SATID
!       write(123,*) amb1c_scnlin, amb1c_scnlinyr, amb1c_scnlindy,       &
!     & amb1c_scnlintime, amb1c_qualind, amb1c_scanqual,                 &
!     & amb1c_chanqual, amb1c_instrtemp1, amb1c_instrtemp2,              &
!     & amb1c_spare1, amb1c_latlon, amb1c_angles,                        &
!     & amb1c_scalti, amb1c_spare2,' BTTTT', amb1c_btemps                &!, amb1c_dataqual,
!     & amb1c_filler
         ifova=1
         do ifov = 1 , iBNFOVS , 3

           IVNMA(il+IS,ifova,1) = 200                               ! NVNUMB(59)
           ZPOBA(il+IS,ifova,1) = 3.0                               ! NCMSSIA
           ZPRLA(il+IS,ifova,1) = FLOAT(amb1c_scnlin)               ! NCMSCLA
           ZVARA(il+IS,ifova,1) = FLOAT(ifov)                       ! NCMFOVA

           IVNMA(il+IS,ifova,2) = 200                               ! NVNUMB(59)
           ZPOBA(il+IS,ifova,2) = FLOAT(amb1c_h_satht*100)          ! NCMSTHA
           ZPRLA(il+IS,ifova,2) = FLOAT(amb1c_angles(1,ifov))*0.01  ! NCMSAZA
           ZVARA(il+IS,ifova,2) = FLOAT(amb1c_angles(2,ifov))*0.01  ! NCMSABA

           IVNMA(il+IS,ifova,3) = 200                               ! NVNUMB(59)
           ZPOBA(il+IS,ifova,3) = FLOAT(amb1c_angles(3,ifov))*0.01  ! NCMSOZA
           ZPRLA(il+IS,ifova,3) = FLOAT(amb1c_angles(4,ifov))*0.01  ! NCMSOBA
           ZVARA(il+IS,ifova,3) = RABSO

           ZLATA(il+IS,ifova)    = FLOAT(amb1c_latlon(1,ifov))*0.0001
           ZLONA(il+IS,ifova)    = FLOAT(amb1c_latlon(2,ifov))*0.0001

           do ich = 1 , iBnchan

             IVNMA(il+IS,ifova,3+ich) = 119                          ! NVNUMB(50)
             ZPOBA(il+IS,ifova,3+ich) = FLOAT(ich)                   ! Channel number
             ZPRLA(il+IS,ifova,3+ich) = RABSO
             if(amb1c_btemps(ich,ifov).ne.-999999)  then
               ZVARA(il+IS,ifova,3+ich) =                               &
     &         FLOAT(amb1c_btemps(ich,ifov))/100. ! value of the Tb
             else
               ZVARA(il+IS,ifova,3+ich) =                               &
     &        -FLOAT(amb1c_btemps(ich,ifov))
             end if
           end do
           iob = iob + 1
           ifova = ifova + 1
         end do
         il =il + 1
       end do

       IOBTOT = iob
       NLINE = il

      close(22)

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


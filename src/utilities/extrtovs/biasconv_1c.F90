  PROGRAM BIASCONV
! program to combine reg and scan bias file from rtovs /atovs to a bcor.dat file
 
! input file "coefs_noaa" contains one or more files concatenated together

! output a file call "bcor.noaa"

  USE RAD_BIAS_1C_UTI
  IMPLICIT NONE

! DOUBLE PRECISION :: z1,z2,z3,zsat,zyy,zmm,zdd 
  REAL(KIND=LONG)  :: z1,z2,z3,zsat,zyy,zmm,zdd 
  INTEGER, PARAMETER :: max_sat  = 20             ! Maximum number of sats           
  INTEGER, PARAMETER :: max_pred = 8              ! Maximum number of predictors.
  INTEGER, PARAMETER :: lat_band = 18             ! Maximum number of lat bands
  INTEGER, PARAMETER :: scanp    = 90             ! Maximum number of scans

! Parameters to be written to the top of the bias file 
! to describe how many satellites and subtypes are included.

  INTEGER           :: no_sat  = 4
  INTEGER           :: sat_offset  = 14
  INTEGER, PARAMETER :: no_sub  = 3
  INTEGER, PARAMETER :: no_chan = 47
  INTEGER           :: maxchan = 27
  INTEGER, PARAMETER :: jcoefs = 15 


  INTEGER :: iutmp = 77
  INTEGER :: icoefs = 0
  INTEGER :: i, i1,i2,j,k, ic, ksat, isat, isub, offset,nchans,band,nchan,kscan2
  INTEGER :: NX(max_sat,no_sub), jband(max_sat,no_sub),IRTYPE(max_sat,no_sub),KSCAN(max_sat,no_sub),NCH(max_sat,no_sub)
  INTEGER :: NXX , IRTYPEX ,KSCANX ,JBANDX,KSUB,NO_SUBS,jsub_off


! DOUBLE PRECISION ::  bccoef(no_chan,max_pred+1,max_sat,no_sub) , sccoefb(no_chan,scanp,lat_band,max_sat,no_sub) 
  REAL(KIND=LONG)  ::  bccoef(no_chan,max_pred+1,max_sat,no_sub) , sccoefb(no_chan,scanp,lat_band,max_sat,no_sub) 

  INTEGER  sat(max_sat,no_sub), yy(max_sat,no_sub), mm(max_sat,no_sub), dd(max_sat,no_sub)
  INTEGER ::  vers = 1             ! Namelist
  INTEGER :: SATS(20),SATSID(20)
  NAMELIST /INPUTS/  SATS,SATSID,LAMSUB_FULL
  print * ,' start bias_conv '

  LAMSUB_FULL=.FALSE.

  bccoef(no_chan,max_pred+1,max_sat,no_sub) = 0.0
  sccoefb(no_chan,scanp,lat_band,max_sat,no_sub) = 0.0
  KSCAN = 18
  NCH  = 27
  JBAND = 18
  NX    = 4
  open(99,file='trace_coef_n16.dat')
  open(98,file='trace_coef_n15.dat')
  open(97,file='trace_coef_n17.dat')
  open(96,file='trace_coef_n18.dat')
  open(95,file='trace_coef_mt02.dat')

  READ(5,INPUTS,END=100)
  WRITE(6,INPUTS)

  100 CONTINUE

  OPEN(19,FORM='UNFORMATTED',FILE='coefs_noaa_in',STATUS='UNKNOWN')

  icoefs = icoefs + 1
  READ(19,END=110,ERR=120) zsat, zyy, zmm, zdd,NXX,IRTYPEX ,KSCANX ,JBANDX          

   
  DO i=1,10
  if( zsat == SATS(i) )ksat = SATSID(i)
  ENDDO

    no_subs=no_sub
   if( zsat < 200 .and. zsat > 10 ) then 
      sat_offset=4
      no_sat=3
      no_subs=1
   endif

   if( zsat > 210 .and. zsat < 240 ) then
      sat_offset=8 
      no_sat=7
      no_subs=3
   endif

   if( zsat > 240 .and. zsat < 600 ) then
      sat_offset=10
      no_sat=5
      no_subs=1
   endif

   if( zsat > 700 .and. zsat < 800 ) then
      sat_offset=0
      no_sat=5
      no_subs=3
   endif
   if( zsat < 10 ) then
      sat_offset=1
      no_sat=1
      no_subs=3
   endif


  isat = ksat - sat_offset

  if( IRTYPEX == -1 ) NCHANS = 27 
  if( IRTYPEX == -1 ) OFFSET= 1 
  if( IRTYPEX == -1 ) KSUB  = 2 
  if( IRTYPEX /= -1 ) KSUB  = 3 
  if( IRTYPEX == 0 ) NCHANS = 20 
! 2 METEOSAT channels
  if( IRTYPEX == 0 .and. zsat < 200 .and. zsat > 10 ) NCHANS = 2  
  if( IRTYPEX == 0 )  OFFSET = 1  
  if( IRTYPEX == 1 ) NCHANS = 4
  if( IRTYPEX == 1 )  OFFSET =21 
  if( IRTYPEX == 2 ) NCHANS = 3
  if( IRTYPEX == 2 )  OFFSET = 25 
  if( IRTYPEX == 3 ) NCHANS = 15 
  if( IRTYPEX == 3 )  OFFSET = 28
  if( IRTYPEX == 4 ) NCHANS = 5  
  if( IRTYPEX == 4 )  OFFSET = 43  
  if( IRTYPEX == 15 ) NCHANS = 5
  if( IRTYPEX == 15 )  OFFSET = 43
  if( IRTYPEX == 6 ) NCHANS = 7  
  if( IRTYPEX == 6 )  OFFSET = 1   
  if( IRTYPEX == 6 )  KSUB   = 1   
  if( IRTYPEX == 7 .and. zsat > 700 ) NCHANS = 8  
  if( IRTYPEX == 7 )  OFFSET = 1  
  if( IRTYPEX == 7 )  KSUB   = 3   
  if( IRTYPEX == 8 .and. zsat > 700 ) NCHANS = 8  
  if( IRTYPEX == 8 )  OFFSET = 1  
  if( IRTYPEX == 8 )  KSUB   = 3   
  PRINT * ,' new file ****************************'
  PRINT * ,' '
  PRINT * ,' bias file header coefs set ',icoefs
  PRINT * ,' '
  PRINT * ,' sat ',zsat, ksat , zyy, zmm, zdd, ' subtype ',KSUB
  PRINT * ,' '
  PRINT *,' no preds ', NXX,' sensor ',IRTYPEX,' scans',KSCANX,' bands ',JBANDX        
  PRINT * ,' '
  print * , ' load  coefs'
  PRINT * ,' '
  print * , ' NCHANS ',NCHANS , 'OFFSET ',OFFSET
  PRINT * ,' '

  NX(ksat,ksub) = NXX
  KSCAN(ksat,ksub) = KSCANX
  JBAND(ksat,ksub) = JBANDX
  NCH(ksat,ksub) = NCHANS

   yy (ksat,ksub)   = int(zyy)
   dd (ksat,ksub)   = int(zdd)
   mm (ksat,ksub)   = int(zmm)

! first pass 

  if( icoefs == 1) then

      if( zsat < 200 .and. zsat > 10 ) OPEN(iutmp,FORM='FORMATTED',FILE='bcor_meto')
      if( zsat >= 200 .and. zsat < 211 ) OPEN(iutmp,FORM='FORMATTED',FILE='bcor_noaa')
      if( zsat >= 211 .and. zsat < 700 ) OPEN(iutmp,FORM='FORMATTED',FILE='bcor_ssmi')
      if( zsat >= 700 .and. zsat < 800 ) OPEN(iutmp,FORM='FORMATTED',FILE='bcor_noaa')
      if( zsat < 10 ) OPEN(iutmp,FORM='FORMATTED',FILE='bcor_mtop')
      
   yy    = int(zyy)
   dd    = int(zdd)
   mm    = int(zmm)

  endif

  IF (NXX <= max_pred) THEN

    DO i=1,maxchan 
    
    if(i <= nchans )then
                     READ(19,end=110) ic, z1, z2, z3, bccoef(i+offset-1,1:NXX+1,ksat,ksub)
    else
                     READ(19,end=110)   
    endif    

! print * ,ic, bccoef(i+offset-1,1:NXX+1,ksat,ksub),NXX,ksat,ksub,i
! print * , ' bccoef(i+offset-1,1:NXX+1,ksat,ksub),',i+offset-1,ksat,ksub

         do i1=1,maxchan
          do j=1,max_pred+1
           do i2=1,no_sat   
            do k=1,no_sub
              if(bccoef(i1,j,i2,k) < -1.e20 )bccoef(i1,j,i2,k) = 0.0
              if(bccoef(i1,j,i2,k) >  1.e20 )bccoef(i1,j,i2,k) = 0.0
            enddo
           enddo
          enddo
         enddo

    ENDDO

    DO i=1,maxchan 
      DO band=1, lat_band
!      if((i+offset-1) <= 47 )then

    if(i <= nchans )then
         READ(19) ic, sccoefb(i+offset-1,1:KSCANX,band,ksat,ksub)
       else
         READ(19) ic
       endif

      ENDDO
! print * ,ic, sccoefb(i+offset-1,1:KSCANX,1,ksat,ksub),KSCANX,ksat,ksub,i
! print * , ' sccoefb(i+offset-1,1:KSCANX,1,ksat,ksub),',i+offset-1,ksat,ksub
    ENDDO

  ELSE
    PRINT *, 'TOO MANY PREDICTORS, INCREASE ARRAY SIZE'
  ENDIF


  GO TO 100

  110 CONTINUE

  print * ,' end of input no of sets of coefs ', icoefs-1

! now load up output formatted file

     WRITE(iutmp,203) no_sat, sat_offset, no_subs
  203 FORMAT(1X,I2,I6,I6)

  DO isat = 1 + sat_offset, no_sat + sat_offset

    DO isub = 1, no_subs
      jsub_off=0
      nchan=27 
      if(zsat < 200 .and. zsat > 10) then 
         jsub_off=2
         nchan=2 
      endif
      if(zsat > 210  ) then
         jsub_off=0
         nchan=7
      endif

      kscan(isat,isub)=18
      kscan2=18
      if(  isub == 3 .and. zsat < 241 ) then 
         nchan=47
         nch(isat,isub)=47
         if (.not.LAMSUB_FULL) then
           kscan(isat,isub)=30
           kscan2=kscan(isat,isub)/2
         else
           kscan(isat,isub)=90
           kscan2=kscan(isat,isub)
         endif
       endif
      if(  isub == 3 .and. zsat > 700 ) then
         nchan=47
         nch(isat,isub)=47
         kscan(isat,isub)=30
         kscan2=kscan(isat,isub)/2
       endif


    WRITE(iutmp,*) 'HEADER'
    WRITE(iutmp,200) isat, isub, nchan,float( yy(isat,isub+jsub_off)),float( mm(isat,isub+jsub_off))  &
          , float(dd(isat,isub+jsub_off)), vers, NX(isat,isub+jsub_off)
    200 FORMAT(1X,I2,',',I2,',',I3,',',F7.0,',',F4.0,',',F4.0,',',I3,',',I4)

    WRITE(iutmp,*) 'BIAS COEFFICIENTS'
    DO i=1,nchan           
      WRITE(iutmp,201) i, bccoef(i,1:NX(isat,isub+jsub_off)+1,isat,isub+jsub_off)
!   print * ,'bccoefxx i,1:NX(isat,isub)+1,isat,isub ',i,isat,isub+jsub_off
!   if(isat == 13 )&
!                print * ,i, bccoef(i,1:NX(isat,isub)+1,isat,ksub),NX(isat,isub)+1,isat,isub
    ENDDO
    201 FORMAT(I3,8F16.8)

     if (zsat > 200 .OR. zsat < 10 ) then


    WRITE(iutmp,10) 'SCAN COEFFICIENTS', lat_band,kscan(isat,isub+jsub_off)
    10 FORMAT(1X,A17,I4,I3)
    
    IF (.NOT.LAMSUB_FULL) THEN
      DO i=1, nchan              
        DO band=1, lat_band
!  p  rint * ,' scan c loop ',i,band,ksat,isub,isat,jsub_off,kscan2
!        if(band == 1 .and. isat == 15  )print * ,'d ',i,ic,sccoefb(i,1:3,band,ksat,isub),isat
!        WRITE(6,*) i ,kscan2,band,isat,isub+jsub_off
!         WRITE(6,202) i, sccoefb(i,1:kscan2,band,isat,isub+jsub_off)
          WRITE(iutmp,204) i, sccoefb(i,1:kscan2,band,isat,isub+jsub_off)
         if( isat == 15 .and. isub == 3 )WRITE(iutmp,202) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 16 .and. isub == 3 )WRITE(iutmp,204) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 17 .and. isub == 3 )WRITE(iutmp,204) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 18 .and. isub == 3 )WRITE(iutmp,204) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 19 .and. isub == 3 )WRITE(iutmp,204) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 20 .and. isub == 3 )WRITE(iutmp,204) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( zsat > 700 .and. isub == 3 )WRITE(iutmp,202) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
!  p  rint * ,' scan c loop ',i,band,ksat,isub,isat,jsub_off,kscan2
        ENDDO
      ENDDO
    ELSE
      DO i=1, nchan
        DO band=1, lat_band
!  p  rint * ,' scan c loop ',i,band,ksat,isub,isat,jsub_off,kscan2
!        if(band == 1 .and. isat == 15  )print * ,'d ',i,ic,sccoefb(i,1:3,band,ksat,isub),isat
!        WRITE(6,*) i ,kscan2,band,isat,isub+jsub_off
!         WRITE(6,202) i, sccoefb(i,1:kscan2,band,isat,isub+jsub_off)
          WRITE(iutmp,208) i, sccoefb(i,1:kscan2,band,isat,isub+jsub_off)
         if( isat == 15 .and. isub == 3 )WRITE(iutmp,202) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 16 .and. isub == 3 )WRITE(iutmp,205) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 17 .and. isub == 3 )WRITE(iutmp,205) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 18 .and. isub == 3 )WRITE(iutmp,205) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 19 .and. isub == 3 )WRITE(iutmp,205) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( isat == 20 .and. isub == 3 )WRITE(iutmp,205) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
         if( zsat > 700 .and. isub == 3 )WRITE(iutmp,202) i, sccoefb(i,kscan2:kscan(isat,isub),band,isat,isub)
!  p  rint * ,' scan c loop ',i,band,ksat,isub,isat,jsub_off,kscan2
        ENDDO
      ENDDO
    ENDIF
    ! ROGER
    if( isat == 16 .and. isub == 3 ) then
       do band =1,lat_band 
         WRITE(99,*) 'band = ', band
         do i=1, nchan
            WRITE(99,*) i,sccoefb(i,1:kscan(isat,isub),band,isat,isub)
         end do
       end do
    end if
    if( isat == 15 .and. isub == 3 ) then
       do band =1,lat_band
         WRITE(98,*) 'band = ', band
         do i=1, nchan
            WRITE(98,*) i,sccoefb(i,1:kscan(isat,isub),band,isat,isub)
         end do
       end do
    end if
    if( isat == 17 .and. isub == 3 ) then
       do band =1,lat_band
         WRITE(97,*) 'band = ', band
         do i=1, nchan
            WRITE(97,*) i,sccoefb(i,1:kscan(isat,isub),band,isat,isub)
         end do
       end do
    end if
    if( isat == 18 .and. isub == 3 ) then
       do band =1,lat_band 
         WRITE(96,*) 'band = ', band
         do i=1, nchan
            WRITE(96,*) i,sccoefb(i,1:kscan(isat,isub),band,isat,isub)
         end do
       end do
    end if
    if( isat < 10 .and. isub == 3 ) then
       do band =1,lat_band 
         WRITE(95,*) 'band = ', band
         do i=1, nchan
            WRITE(95,*) i,sccoefb(i,1:kscan(isat,isub),band,isat,isub)
         end do
       end do
    end if
    202 FORMAT(I3,18F6.2)
    204 FORMAT(I3,46F6.2)
    205 FORMAT(I3,46F6.2)
    208 FORMAT(I3,90F6.2)


   else

            WRITE(iutmp,'(A22)') ' SCAN COEFFICIENTS 999'
  endif

    ENDDO

  ENDDO
  STOP
  120 CONTINUE

      print * ,' error on input file '
      stop "error on input file"

  END PROGRAM BIASCONV

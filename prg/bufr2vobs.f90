      PROGRAM bufr2vobs
!
      use glKIND, only: jpim,jprb,jprd
      use konstants, only : ini_constants,epsilo,gravit
      implicit none
!
!     Extraction of synop and radiosonde data for verification purposes
!     Output of extracted data in a simple ASCII file
!
!     Ulf Andrae, SMHI 2020
!
!-----------------------------------------------------------------------

      INTEGER(KIND=jpim), PARAMETER :: version_flag = 4
      INTEGER(KIND=jpim), PARAMETER :: maxsvar      = 29
      INTEGER(KIND=jpim), PARAMETER :: maxtvar      = 11
      INTEGER(KIND=jpim), PARAMETER :: nlev_t_max   = 15

      REAL(KIND=jprd), PARAMETER :: rmisval = -99._jprd
      REAL(KIND=jpim), PARAMETER :: imisval = -99
      REAL(KIND=jprb), PARAMETER :: rhlim = 102._jprb
!
! Saturation vapour pressure tables and functions
 
#include "ESCOM.inc"
#include "ESAT_JPRD.inc"
 
!
!----------------------------------------------------------------------
!
!     namelist variables : Date and radiosonde data levels
!
      INTEGER(KIND=jpim) :: pres_t(nlev_t_max)
      INTEGER(KIND=jpim) :: nlev_t,print_lev
      INTEGER(KIND=jpim) :: year,month,day,hour,minute,second, &
                            synop_win,temp_win
      LOGICAL :: lonlywater,luse_list,ln75
      REAL(KIND=jprd) :: vi_limit,lc_limit,cb_limit,cb_at_fog, &
                         max_cb,max_windh,max_temph
      CHARACTER(LEN=100) :: filename = '#'

      namelist/oextr/year,month,day,hour,minute,second,           &
                     nlev_t,pres_t,                               &
                     lonlywater,luse_list,synop_win,temp_win,     &
                     vi_limit,lc_limit,cb_limit,cb_at_fog,max_cb, &
                     max_windh,max_temph,ln75,print_lev,filename
!
!-----------------------------------------------------------------------
!
!     arrays for SYNOP data
!
      INTEGER(KIND=jpim) n_dim_s,n_s,n_s_useful,n_v_useful
      PARAMETER (n_dim_s=15000)
      INTEGER(KIND=jpim) stnr_s(n_dim_s),stnr, &
                         ch_ind,nn_ind,lc_ind,n7_ind, &
                         vi_ind,td_ind,tt_ind,ff_ind, &
                         tth_ind,ffh_ind

      REAL(KIND=jprd), target :: allvar_s(0:maxsvar,n_dim_s)
      REAL(KIND=jprd), pointer :: &
     &         tt_s(:),td_s(:),rh_s(:),                         &
     &         pp_s(:),qq_s(:),ps_s(:),                         &
     &         lat_s(:),lon_s(:),height_s(:),                   &
               ff_s(:),dd_s(:),ffh_s(:),tth_s(:)
      REAL(KIND=jprb), allocatable :: lat_sb(:),lon_sb(:),height_sb(:)

      LOGICAL :: useful_s(n_dim_s) ,useful_sv(maxsvar-3)
!
!-------------------------------------------------------------------------------
!
!     arrays for radiosonde (TEMP) data
!
      INTEGER(KIND=jpim) n_dim_t,n_t,n_t_useful
      PARAMETER (n_dim_t=1200)
      CHARACTER(LEN=20) :: nam_t(n_dim_t)
      CHARACTER(len=60 ) :: cformat,cvars_s(maxsvar,2),cvars_t(maxtvar,2)
      CHARACTER(len=200) :: ctmp
      INTEGER(KIND=jpim) :: stnr_t(n_dim_t),bkp_s(maxsvar)
      REAL(KIND=jprb) :: qc_s(maxsvar,2),qc_t(maxtvar,2)
      REAL(KIND=jprd), TARGET :: allvar_t(0:maxtvar,nlev_t_max,n_dim_t)
      REAL(KIND=jprd), POINTER :: &
     &     lat_t(:),lon_t(:),height_t(:), &
     &     fi_t(:,:),tt_t(:,:),td_t(:,:), &
     &     qq_t(:,:),rh_t(:,:),pp_t(:,:)
      REAL(KIND=jprb), allocatable :: lat_tb(:),lon_tb(:)

      LOGICAL :: useful_t(n_dim_t)

      REAL(KIND=jprd), ALLOCATABLE :: wvar(:)

      CHARACTER(LEN=6) :: desc_s(maxsvar),desc_t(maxtvar)
      INTEGER(KIND=jpim) :: acct_s(maxsvar),acct_t(maxtvar)
!
!-------------------------------------------------------------------------------
!
!     various declarations
!
      INTEGER(KIND=jpim) ierr
      INTEGER(KIND=jpim) unit
      INTEGER(KIND=jpim) j,jlev,k,kk
      CHARACTER(len=20) filnam
!
!-------------------------------------------------------------------------------
!
!     Water vapour saturation pressure tables and constants
!
      CALL ini_constants
      CALL tabdef
!
!-------------------------------------------------------------------------------
!
!     Namelist defaults and read
!
      cvars_s(:,:) ='#'
      bkp_s(:)     = 0
      qc_s(:,1)    = -HUGE(1.0_jprb)
      qc_s(:,2)    =  HUGE(1.0_jprb)

      cvars_s(01,1)='latitude'
         qc_s(01,:)= (/-90._jprb,90._jprb/)
      cvars_s(02,1)='longitude'
         qc_s(02,:)= (/-360._jprb,360._jprb/)
      cvars_s(03,1)='heightOfStation'
      cvars_s(04,1)='cloudCoverTotal'
      cvars_s(05,1)='windDirectionAt10M'
      cvars_s(05,2)='windDirection'
        bkp_s(05  )= 2
         qc_s(05,:)= (/0._jprb,360._jprb/)
      cvars_s(06,1)='windSpeedAt10M'
      cvars_s(06,2)='windSpeed'
        bkp_s(06  )= 2
      cvars_s(07,1)='airTemperatureAt2M'
      cvars_s(07,2)='airTemperature'
        bkp_s(07  )= 2
         qc_s(07,:)= (/173._jprb,373._jprb/)
      cvars_s(08,1)='dewpointTemperatureAt2M'
      cvars_s(08,2)='dewpointTemperature'
        bkp_s(08  )= 2
         qc_s(08,:)= (/173._jprb,373._jprb/)
      cvars_s(09,1)='relativeHumidityAt2M'
      cvars_s(09,2)='relativeHumidity'
        bkp_s(09  )= 2
         qc_s(09,:)= (/0.1_jprb,120._jprb/)
      cvars_s(10,1)='specificHumidityAt2M'
      cvars_s(10,2)='specificHumidity'
        bkp_s(10  )= 2
      cvars_s(11,1)='nonCoordinatePressure'
         qc_s(11,:)= (/100._jprb,110000._jprb/)
      cvars_s(12,1)='pressureReducedToMeanSeaLevel'
         qc_s(12,:)= (/1._jprb,110000._jprb/)
      cvars_s(13,1)='horizontalVisibility'
         qc_s(13,1)= 0._jprb
      cvars_s(14,1)='maximumTemperatureAt2MPast12Hours'
      cvars_s(14,2)='maximumTemperatureAtHeightAndOverPeriodSpecified'
        bkp_s(14  )= 1
         qc_s(14,:)= (/173._jprb,373._jprb/)
      cvars_s(15,1)='minimumTemperatureAt2MPast12Hours'
      cvars_s(15,2)='minimumTemperatureAtHeightAndOverPeriodSpecified'
        bkp_s(15  )= 1
         qc_s(15,:)= (/173._jprb,373._jprb/)
      cvars_s(16,1)='highestGustDuringThe10MinutePeriodPrecedingObservation'
         qc_s(16,1)= 0._jprb
      cvars_s(17,1)='maximumWindGustSpeed'
         qc_s(17,1)= 0._jprb
      cvars_s(18,1)='maximumMeanWindSpeed'
         qc_s(18,1)= 0._jprb
      cvars_s(19,1)='totalPrecipitationPast1Hour'
      cvars_s(20,1)='totalPrecipitationPast3Hours'
      cvars_s(21,1)='totalPrecipitationPast6Hours'
      cvars_s(22,1)='totalPrecipitationPast12Hours'
      cvars_s(23,1)='totalPrecipitationPast24Hours'
      cvars_s(24,1)='totalSnowDepth'
      cvars_s(25,1)='lowClouds'
      cvars_s(26,1)='cloudBase'
      cvars_s(27,1)='cloud7500'
      cvars_s(28,1)='heightOfSensorAboveLocalGroundOrDeckOfMarinePlatform:airTemperature'
        bkp_s(28  )= -1
      cvars_s(29,1)='heightOfSensorAboveLocalGroundOrDeckOfMarinePlatform:windSpeed'
        bkp_s(29  )= -1

      qc_t(:,1)    = -HUGE(1.0_jprb)
      qc_t(:,2)    =  HUGE(1.0_jprb)

      cvars_t( :,:)='#'
      cvars_t(01,1)='latitude'
      cvars_t(02,1)='longitude'
      cvars_t(03,1)='heightOfStation'
      cvars_t(03,2)='height'

      cvars_t(04,1)='pressure'
      cvars_t(05,1)='nonCoordinateGeopotential'
      cvars_t(05,2)='nonCoordinateGeopotentialHeight'
      cvars_t(06,1)='airTemperature'
      cvars_t(07,1)='relativeHumidity'
      cvars_t(08,1)='windDirection'
      cvars_t(09,1)='windSpeed'
      cvars_t(10,1)='specificHumidity'
      cvars_t(11,1)='dewpointTemperature'

      nlev_t     = 0
      pres_t(:)  = imisval
      luse_list  = .FALSE.
      lonlywater = .TRUE.
      filnam     = ''
      synop_win  = 1800
      temp_win   = 21600
      lc_limit   = 2._jprd
      cb_limit   = 2000._jprd
      max_cb     = -1._jprd
      vi_limit   = 1000._jprd
      cb_at_fog  = 10._jprd
      max_windh  = 100._jprd
      max_temph  = 2.5_jprd
      ln75       = .FALSE.
      print_lev  = 0

      year       = 0
      day        = 0
      month      = 0
      hour       = 0
      minute     = 0
      second     = 0

      OPEN(4,file='oextr.dat')
      READ(4,oextr)
      WRITE(6,oextr)
      CLOSE(4)

      WHERE ( pres_t /= imisval ) pres_t=pres_t*100

      ! Check pressure level input
      DO jlev=1,nlev_t-1
         IF ( pres_t(jlev) < pres_t(jlev+1) ) THEN
            WRITE(6,*)'Please give pressure list from bottom to top'
            WRITE(6,*)pres_t(1:nlev_t)
            CALL abort
         ENDIF
      ENDDO


!
!     Set output array to missing value indicator
!
      acct_s(:) = 0
      j=1
      lat_s    => allvar_s(j  ,:)
      lon_s    => allvar_s(j+1,:)
      height_s => allvar_s(j+2,:)
      desc_s(j:j+2) = (/'LA','LO','HS'/)

      j=j+3
      nn_ind=j
      desc_s(j:j+2) = (/'NN','DD','FF'/)
      dd_s => allvar_s(j+1,:)
      ff_s => allvar_s(j+2,:)
      ff_ind = j+2

      j=j+3
      tt_ind = j
      td_ind = j+1
      tt_s => allvar_s(j  ,:)
      td_s => allvar_s(j+1,:)
      rh_s => allvar_s(j+2,:)
      qq_s => allvar_s(j+3,:)
      desc_s(j:j+3) = (/'TT','TD','RH','QQ'/)

      j=j+4
      ps_s => allvar_s(j,:)
      desc_s(j) = 'PSS'

      j=j+1
      pp_s => allvar_s(j,:)
      vi_ind = j+1
      desc_s(j:j+6) = (/'PS','VI','TX','TN','GG','GX','FX'/)

      j=j+7
      desc_s(j:j+4) = (/'PE1 ','PE3 ','PE6 ','PE12','PE24'/)
      acct_s(j:j+4) = (/1,3,6,12,24/)

      j=j+5
      desc_s(j:j+2) = (/'DSN','LC ','CH '/)
      lc_ind = j+1
      ch_ind = j+2

      j=j+3
      desc_s(j:j+2) = (/'N75','FFH','TTH'/)
       n7_ind = j
      ffh_ind = j+1
      tth_ind = j+2
      ffh_s => allvar_s(j+1,:)
      tth_s => allvar_s(j+2,:)

      IF ( print_lev > 0 ) THEN
       WRITE(6,*)'SYNOP setup summary'
       WRITE(6,*)' (number,fallback strategy,qc low,qc high,desc,bufr name)'
       DO j=1,maxsvar
        ctmp = ctmp//','//TRIM(cvars_s(j,2))
        WRITE(6,'(1X,I2,1X,I2,1X,2(EN14.3E3,1X),A4,A3,A60)') &
        j,bkp_s(j),qc_s(j,:),desc_s(j),'-> ',cvars_s(j,1)
        IF (TRIM(cvars_s(j,2)) /= '#' ) WRITE(6,'(14X,A60)')cvars_s(j,2)
       ENDDO
       WRITE(6,*)
      ENDIF

      acct_t(:) = 0

      j=1
      lat_t    => allvar_t(j  ,1,:)
      lon_t    => allvar_t(j+1,1,:)
      height_t => allvar_t(j+2,1,:)
      desc_t(j:j+2) = (/'LA','LO','HS'/)

      j=j+3
      desc_t(j:j+7) = (/'PP','FI','TT','RH','DD','FF','QQ','TD'/)
      pp_t => allvar_t(j  ,:,:)
      fi_t => allvar_t(j+1,:,:)
      tt_t => allvar_t(j+2,:,:)
      rh_t => allvar_t(j+3,:,:)
      qq_t => allvar_t(j+6,:,:)
      td_t => allvar_t(j+7,:,:)

      IF ( print_lev > 0 ) THEN
       WRITE(6,*)'TEMP setup summary'
       DO j=1,maxtvar
        WRITE(6,'(1X,I2,1X,A5,A3,A60)')j,desc_t(j),'-> ',cvars_t(j,1)
        IF (TRIM(cvars_t(j,2)) /= '#' ) WRITE(6,'(14X,A60)')cvars_t(j,2)
       ENDDO
       WRITE(6,*)
      ENDIF
      
!
!-------------------------------------------------------------------------------
      IF (luse_list) THEN
!
!      read station-list SYNOP (synop.list)
!
       unit = 20
       if (jprb==jprd) then
         CALL rdsynoplist(unit,n_dim_s,n_s,                                &
     &                    stnr_s,lat_s,lon_s,height_s)
       else
         allocate(lat_sb(n_dim_s),lon_sb(n_dim_s),height_sb(n_dim_s))
         CALL rdsynoplist(unit,n_dim_s,n_s,                                &
     &                    stnr_s,lat_sb,lon_sb,height_sb)
         lat_s(1:n_dim_s) = lat_sb(1:n_dim_s)
         lon_s(1:n_dim_s) = lat_sb(1:n_dim_s)
         height_s(1:n_dim_s) = height_sb(1:n_dim_s)
         deallocate(lat_sb,lon_sb,height_sb)
       endif
!
!-------------------------------------------------------------------------------
!
!      read station-list TEMP (temp.list)
!
       unit = 20
       if (jprb==jprd) then
         CALL rdtemplist(unit,n_dim_t,n_t,                                 &
     &                   nam_t,stnr_t,lat_t,lon_t)
       else
         allocate(lat_tb(n_dim_t),lon_tb(n_dim_t))
         CALL rdtemplist(unit,n_dim_t,n_t,                                 &
     &                   nam_t,stnr_t,lat_tb,lon_tb)
         lat_t(1:n_dim_t) = lat_tb(1:n_dim_t)
         lon_t(1:n_dim_t) = lat_tb(1:n_dim_t)
         deallocate(lat_tb,lon_tb)
       endif
!
      else
        stnr_t(:) = 0
        stnr_s(:) = 0
      ENDIF

!-------------------------------------------------------------------------------
!
!     Read BUFR data file
!
      CALL crack_bufr(print_lev,luse_list,ln75,               &
     &            filename,                                   &
     &            year,month,day,hour,minute,second,          &
     &            synop_win,temp_win,rmisval,                 &
     &            n_dim_s,maxsvar,stnr_s,                     &
     &            n_dim_t,maxtvar,stnr_t,nlev_t,nlev_t_max,   &
     &            pres_t,                                     &
     &            ch_ind,nn_ind,lc_ind,n7_ind,                &
     &            vi_ind,td_ind,tt_ind,ff_ind,                &
     &            tth_ind,ffh_ind,                            &
     &            lc_limit,cb_limit,vi_limit,cb_at_fog,       &
     &            max_cb,bkp_s,qc_s,                          &
     &            cvars_s,allvar_s,n_s,                       &
     &            cvars_t,allvar_t,n_t,                       &
     &            ierr)

!
      if( ierr .ne. 0 ) THEN
         WRITE(6,*)' verobs error ierr=',ierr
         stop
      ENDIF

      IF ( .not. luse_list ) THEN
         CALL cross_check_station_id(n_s,stnr_s(1:n_s))
         CALL cross_check_station_id(n_t,stnr_t(1:n_t))
      ENDIF
!
!-------------------------------------------------------------------------------
!
!     Check that geopotential has a monotonic increase
!
      DO j=1,n_t
         DO jlev=1,nlev_t-1
            IF ( ( fi_t(jlev,j) > fi_t(jlev+1,j)                        &
     &             .AND. fi_t(jlev+1,j) > 0 ) .or.                      &
     &             fi_t(jlev,j) < 0._jprd ) THEN
                fi_t(jlev,j) = rmisval
            ENDIF
         ENDDO
      ENDDO
!
!
!-------------------------------------------------------------------------------

!     Filter out stations with strange altitude of measurement
      WHERE ( tth_s(:) > max_temph ) 
       tt_s(:) = rmisval
       td_s(:) = rmisval
      END WHERE

!     Check wind height

      WHERE ( ffh_s(:) > max_windh ) 
       ff_s(:) = rmisval
       dd_s(:) = rmisval
      END WHERE


!
!     Calculate relative humidities
!

      IF (lonlywater) THEN
         DO j=1,n_s
            if( tt_s(j) .gt. 100._jprb .AND.                            &
     &          tt_s(j) .lt. 373._jprb .AND.                            &
     &          td_s(j) .gt. 100._jprb .AND.                            &
     &          td_s(j) .lt. 373._jprb ) THEN

                rh_s(j) = 100._jprb*esatw(td_s(j))/                &
     &                              esatw(tt_s(j))

              IF ( rh_s(j) .gt. rhlim ) THEN
                rh_s(j) = rmisval
                td_s(j) = rmisval
                tt_s(j) = rmisval
              ENDIF

              rh_s(j)=MIN(100._jprb,rh_s(j))

              if( ps_s(j) .gt. 0._jprb .AND. td_s(j) .gt. 100._jprb)    &
     &            qq_s(j) = epsilo *                                &
     &            esatw(td_s(j))/ps_s(j)

            ENDIF
         ENDDO
!
         DO j=1,n_t
            DO jlev=1,nlev_t
               if( tt_t(jlev,j) .gt. 100._jprb .AND.                    &
                   tt_t(jlev,j) .lt. 373._jprb .AND.                    &
                   td_t(jlev,j) .gt. 100._jprb .AND.                    &
     &             td_t(jlev,j) .lt. 373._jprb            ) THEN
                   rh_t(jlev,j) = 100._jprb*esatw(td_t(jlev,j))/   &
     &                                      esatw(tt_t(jlev,j))
                 IF ( rh_t(jlev,j) .gt. rhlim ) THEN
                   rh_t(jlev,j) = rmisval
                   td_t(jlev,j) = rmisval
                   tt_t(jlev,j) = rmisval
                 ENDIF

                 rh_t(jlev,j)=MIN(100._jprb,rh_t(jlev,j))

                 if( td_t(jlev,j) .gt. 100._jprb)                       &
     &             qq_t(jlev,j) = epsilo *                          &
     &                            esatw(td_t(jlev,j)) /            &
     &                            pres_t(jlev)
               ENDIF
            ENDDO
         ENDDO
      else
         DO j=1,n_s
            if( tt_s(j) .gt. 100._jprb .AND.                            &
     &          td_s(j) .gt. 100._jprb ) THEN
                rh_s(j) = 100._jprb*esat(td_s(j))/                      &
     &                              esat(tt_s(j))

              IF ( rh_s(j) .gt. rhlim ) THEN
                rh_s(j) = rmisval
                td_s(j) = rmisval
                tt_s(j) = rmisval
              ENDIF

              rh_s(j)=MIN(100._jprb,rh_s(j))

              if( ps_s(j) .gt. 0._jprb .AND. td_s(j) .gt. 100._jprb)    &
     &            qq_s(j) = epsilo *                                &
     &            esat(td_s(j))/ps_s(j)

            ENDIF
         ENDDO
!
         DO j=1,n_t
            DO jlev=1,nlev_t
               if( tt_t(jlev,j) .gt. 100._jprb .AND.                    &
     &             td_t(jlev,j) .gt. 100._jprb            ) THEN
                   rh_t(jlev,j) = 100._jprb*esat(td_t(jlev,j))/         &
     &                                 esat(tt_t(jlev,j))
                 IF ( rh_t(jlev,j) .gt. rhlim ) THEN
                   rh_t(jlev,j) = rmisval
                   td_t(jlev,j) = rmisval
                   tt_t(jlev,j) = rmisval
                 ENDIF

                 rh_t(jlev,j)=MIN(100._jprb,rh_t(jlev,j))

                 if( td_t(jlev,j) .gt. 100._jprb)                       &
     &             qq_t(jlev,j) = epsilo *                          &
     &                            esat(td_t(jlev,j)) /                  &
     &                            pres_t(jlev)
               ENDIF
            ENDDO
         ENDDO
      ENDIF
!
!-------------------------------------------------------------------------------
!
!     Some final rescaling
!
      ! Pascal to hPa
      WHERE ( ps_s(:) /= rmisval ) ps_s(:) = ps_s(:) * 0.01_jprb
      WHERE ( pp_s(:) /= rmisval ) pp_s(:) = pp_s(:) * 0.01_jprb
      WHERE ( pp_t(:,:) /= rmisval ) pp_t(:,:) = pp_t(:,:) * 0.01_jprb
      WHERE ( fi_t(:,:) /= rmisval ) fi_t(:,:) = fi_t(:,:) / gravit

!
!     Check missing value indicator
!
      useful_s = .FALSE.
      n_s_useful = 0
      DO j=1,n_s
         useful_s(j) = ANY(allvar_s(:,j) /= rmisval )
      ENDDO
      n_s_useful = COUNT(useful_s)

      useful_sv = .TRUE.
      IF ( print_lev > 0 ) THEN
        WRITE(6,*)
        WRITE(6,*)'SYNOP stations per parameter'
      ENDIF
      DO j=4,maxsvar
        k=COUNT(allvar_s(j,:) /= rmisval )
        IF ( print_lev > 0 ) &
        WRITE(6,*)' ',cvars_s(j,:),desc_s(j),k
        useful_sv(j-3) = ANY(allvar_s(j,:) /= rmisval)
      ENDDO
      IF ( print_lev > 0 ) WRITE(6,*)
      n_v_useful = COUNT(useful_sv)
      ALLOCATE(wvar(n_v_useful))
!
      useful_t = .FALSE.
      DO j=1,n_t
         useful_t(j) = ANY(allvar_t(:,:,j) /= rmisval )
      ENDDO
      n_t_useful = COUNT(useful_t)

      WRITE(6,*)'Found synop/temp:',n_s_useful,n_t_useful
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!     WRITE output ascii file
!
  998 format(1x,3i6)
 1000 format(1x,i5.5,2F11.5,F8.1)
 1001 format(1x,f5.0,f7.0,f6.1,f6.1,f5.0,f5.0,en13.3e2,f6.1)
!
      cformat='(1x,i7.7,2f11.5,f8.1,XXen14.4e2)'
      WRITE(cformat(22:23),'(I2.2)')n_v_useful
      WRITE(filnam,'(a4,i4,3i2.2)')'vobs',year,month,day,hour
!
      OPEN(16,file=filnam,form='formatted',status='unknown')

      WRITE(6,*)'Writing to:',TRIM(filnam)
!
      WRITE(16,998)n_s_useful,n_t_useful,version_flag
      WRITE(16,*)n_v_useful
      DO j=4,maxsvar
        IF ( useful_sv(j-3) ) WRITE(16,*)desc_s(j),acct_s(j)
      ENDDO

!
      DO j=1,n_s
         IF ( .NOT. useful_s(j) ) CYCLE
         kk = 1
         DO k=4,maxsvar
           IF ( useful_sv(k-3) ) THEN
             wvar(kk) = allvar_s(k,j)
             kk = kk + 1
           ENDIF
         ENDDO
         stnr = NINT(allvar_s(0,j))

         WRITE(16,cformat)stnr,lat_s(j),lon_s(j), &
                          height_s(j),wvar

      ENDDO
!
      WRITE(16,*)nlev_t
      WRITE(16,*)8
      DO j=4,maxtvar
       WRITE(16,*)desc_t(j),acct_t(j)
      ENDDO

      DO j=1,n_t
         IF ( .NOT. useful_t(j) ) CYCLE
         stnr = NINT(allvar_t(0,1,j))
         WRITE(16,1000)stnr,lat_t(j),lon_t(j), &
     &                 height_t(j)
         DO jlev=1,nlev_t
            WRITE(16,1001)allvar_t(4:,jlev,j)
         ENDDO
      ENDDO
!
      close(16)
!
      END PROGRAM bufr2vobs

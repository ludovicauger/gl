      subroutine regroup
     i     ( WVC_Row_Time, Rev_Number, WVC_Row, WVC_Lat, WVC_Lon,
     i     WVC_Quality_Flag, Model_Speed, Model_Dir, Num_Ambigs,
     i     Wind_Speed, Wind_Dir, Wind_Speed_Err, Wind_Dir_Err,
     i     Max_Likelihood_Est, WVC_Selection, Sigma0_In_Cell,
     i     Sigma0_Lat, Sigma0_Lon, Sigma0_Azimuth, Sigma0_Incidence,
     i     Sigma0, Kp_Alpha, Kp_Beta, Kp_Gamma, Sigma0_Atten_Value,
     i     Sigma0_Qual_Flag, Sigma0_Mode_Flag, Sigma0_Surface_Flag,
     i     Num_Fore_Inner, Num_Fore_Outer, Num_Aft_Inner,
     i     Num_Aft_Outer, K_Polar, MP_Rain_Index,NOF_Rain_Index,
     i     Tb_Mean_H, Tb_Mean_V, Tb_StdDev_H, Tb_StdDev_V,
     i     Num_Tb_H, Num_Tb_V, Tb_Rain_Rate, Tb_Attenuation,
     o     WVC_Row_Time_50km, WVC_Row_50km, WVC_Lat_50km, WVC_Lon_50km,
     o     WVC_Quality_Flag_50km, Model_Speed_50km, Model_Dir_50km, 
     &     Num_Ambigs_50km,
     o     Wind_Speed_50km, Wind_Dir_50km, Wind_Speed_Err_50km, 
     &     Wind_Dir_Err_50km,
     o     Max_Likelihood_Est_50km, WVC_Selection_50km, 
     &     Sigma0_In_Cell_50km,
     o     Sigma0_Lat_50km, Sigma0_Lon_50km, Sigma0_Azimuth_50km, 
     &     Sigma0_Incidence_50km,
     o     Sigma0_50km, Kp_Alpha_50km, Kp_Beta_50km, Kp_Gamma_50km, 
     &     Sigma0_Atten_50km,
     o     Sigma0_Qual_Flag_50km, Sigma0_Mode_Flag_50km, 
     &     Sigma0_Surface_50km,
     o     WVC_Col_50km,
     o     Sat_Motion_50km, Num_Fore_Inner_50km, Num_Fore_Outer_50km, 
     &     Num_Aft_Inner_50km, Num_Aft_Outer_50km, K_Polar_50km,
     o     MP_Rain_50km,NOF_Rain_50km, Rn_50km,
     o     skip_wvc, lwrite, ivisit,
     o     Wind_Speed_s, Wind_Dir_s, Num_Ambigs_s, WVC_Selection_s,
     o     Model_Speed_s, Model_Dir_s )

!
!     PURPOSE:
!
!        Regroup 25 km QSCAT data into 50 km bins.
!
!
!     INTERFACE:
!
!
!     METHOD:
!
!
!     EXTERNALS.
!
!          call ave_WVC_Row_Time        |  from AER (TBD)
!          call ave_WVC_LatLon          |  from AER (needs more work)
!          call ave_Model               |  from AER (TBD)
!
!
!     LANGUAGE: f90
!
!
!     Reference.
!
!
!     Author.
!
!          M. Leidner    *AER*       09/06/99
!
!
!     Modifications.
!     30-Jan-2007  resolve sleeping bug; spotted by Christophe Payan
!
!
!     -----------------------------------------------------------------
      USE QINVERT, ONLY : s0_mp_bias, Sat_motion
      USE QRAIN

!     25 km QSCAT data
c  Parameters for QSCAT
c     NumberParameters_Identification, NumberBeams, NumberWindVectorCells
      integer nb, nwvc
      parameter (nb=4, nwvc=76)
c     MaximumWINDs
      integer mwind
      parameter (mwind=4)

c  QSCAT MGDR Data Storage Arrays
      character*24, intent(in) ::  WVC_Row_Time

      real, dimension(nwvc), intent(in) ::
     &              WVC_Lat, WVC_Lon, Model_Speed,
     &              Model_Dir, MP_Rain_Index, 
     &              Tb_Mean_H, Tb_Mean_V, Tb_StdDev_H, Tb_StdDev_V,
     &              Tb_Rain_Rate, Tb_Attenuation

      real, dimension(mwind,nwvc), intent(in) ::
     &              Wind_Speed, Wind_Dir, Wind_Speed_Err,
     &              Wind_Dir_Err, Max_Likelihood_Est

      real, dimension(nb,nwvc), intent(in) ::
     &              Sigma0_Lat, Sigma0_Lon, Sigma0_Azimuth,
     &              Sigma0_Incidence, Sigma0, Kp_Alpha,
     &              Kp_Beta, Kp_Gamma, Sigma0_Atten_Value

      integer, intent(in) :: Rev_Number, WVC_Row

      integer, dimension(nwvc), intent(in) ::
     &              WVC_Quality_Flag, Num_Ambigs, WVC_Selection,
     &              Sigma0_In_Cell, Num_Fore_Inner, Num_Fore_Outer,
     &              Num_Aft_Inner, Num_Aft_Outer, NOF_Rain_Index,
     &              Num_Tb_H, Num_Tb_V

      integer, dimension(nb,nwvc), intent(in) ::
     &              Sigma0_Surface_Flag, Sigma0_Qual_Flag,
     &              Sigma0_Mode_Flag, K_Polar


      integer, dimension(nwvc) :: ioldsum

!     50 km QSCAT data
c     NumberWindVectorCells
      integer, parameter :: nwvc50=38 !  (TBD - replace "nwvc50" with general "nwvcr")
c     MaxiumumSigma0s
      parameter (ms0=4)

c  QSCAT 50 km Data Storage Arrays
      character*24  WVC_Row_Time_50km

      real, dimension(nwvc50), intent(out) ::
     &              WVC_Lat_50km, WVC_Lon_50km,
     &              Model_Speed_50km, Model_Dir_50km

      real, dimension(ms0,nb,nwvc50), intent(out) ::
     &              Sigma0_Lat_50km, Sigma0_Lon_50km,
     &              Sigma0_Azimuth_50km, Sigma0_Incidence_50km,
     &              Sigma0_50km, Kp_Alpha_50km, Kp_Beta_50km,
     &              Kp_Gamma_50km, Sigma0_Atten_50km

      real, dimension(mwind,nwvc50), intent(out) ::
     &              Wind_Speed_50km, Wind_Dir_50km,
     &              Wind_Speed_Err_50km,  Wind_Dir_Err_50km,
     &              Max_Likelihood_Est_50km

      integer, intent(out) :: WVC_Row_50km

!     unchanged from 25 to 50: Rev_Number, Satellite_ID,
!                              Instrument_ID, GMF_ID, Software_ID

      integer, dimension(nwvc50), intent(out) ::
     &              WVC_Quality_Flag_50km, Num_Ambigs_50km,
     &              WVC_Selection_50km, Sigma0_In_Cell_50km,
     &              WVC_Col_50km, Num_Fore_Inner_50km,
     &              Num_Fore_Outer_50km, Num_Aft_Inner_50km,
     &              Num_Aft_Outer_50km

      integer, dimension(ms0,nb,nwvc50), intent(out) ::
     &              Sigma0_Surface_50km,
     &              Sigma0_Qual_Flag_50km,
     &              Sigma0_Mode_Flag_50km,
     &              K_Polar_50km

      real,dimension(ms0,nwvc50), intent(out) ::
     &              MP_Rain_50km,Rn_50km

      integer,dimension(ms0,nwvc50), intent(out) ::
     &              NOF_Rain_50km

      logical, dimension(nwvc50), intent(out) :: skip_wvc
      real, intent(out) ::  Sat_Motion_50km

      logical, intent(inout) :: lwrite
      integer, intent(inout) :: ivisit

      logical :: lprints

!     Storage for two 25 km Rows of data

      integer, parameter :: isample = 2

      real, dimension(isample,mwind,nwvc), intent(inout) ::
     &              Wind_Speed_s, Wind_Dir_s

      integer, dimension(isample,nwvc), intent(inout) ::
     &              Num_Ambigs_s

      real, dimension(isample,nwvc), intent(inout) ::
     &              Model_Speed_s, Model_Dir_s


      character*24, dimension(isample) ::  WVC_Row_Time_s

      real, dimension(isample,nwvc) ::
     &              WVC_Lat_s, WVC_Lon_s

      real, dimension(isample,mwind,nwvc) ::
     &              Wind_Speed_Err_s, Wind_Dir_Err_s,
     &              Max_Likelihood_Est_s

      real, dimension(isample,nb,nwvc) ::
     &              Sigma0_Lat_s, Sigma0_Lon_s,
     &              Sigma0_Azimuth_s, Sigma0_Incidence_s,
     &              Sigma0_s, Kp_Alpha_s,
     &              Kp_Beta_s, Kp_Gamma_s,
     &              Sigma0_Atten_Value_s, Sigma0_Variance_QC_s

      real   , dimension(isample,nwvc) ::  MP_Rain_Index_s

      logical, dimension(isample,nwvc) :: L_Rain_s
      logical, dimension(isample,nwvc) :: L_Dist_s
      real  ,  dimension(isample,nwvc) :: Rn_s

      Logical, dimension(nwvc) :: LDist
      real  ,  dimension(nwvc) :: Rn

      integer, dimension(isample) :: WVC_Row_s, Rev_Number_s

      integer, dimension(isample,nwvc) ::
     &              WVC_Quality_Flag_s,
     &              WVC_Selection_s,
     &              Sigma0_In_Cell_s,
     &              Num_Fore_Inner_s,
     &              Num_Fore_Outer_s, Num_Aft_Inner_s,
     &              Num_Aft_Outer_s,NOF_Rain_Index_s

      integer, dimension(isample,nb,nwvc) :: K_Polar_s,
     &              Sigma0_Qual_Flag_s,
     &              Sigma0_Mode_Flag_s,
     &              Sigma0_Surface_Flag_s

      save :: WVC_Row_Time_s, WVC_Lat_s, WVC_Lon_s,
     &        Wind_Speed_Err_s,
     &        Wind_Dir_Err_s, Max_Likelihood_Est_s,
     &        Sigma0_Lat_s, Sigma0_Lon_s,
     &        Sigma0_Azimuth_s, Sigma0_Incidence_s,
     &        Sigma0_s, Kp_Alpha_s, Kp_Beta_s, Kp_Gamma_s,
     &        Sigma0_Atten_Value_s, Sigma0_Variance_QC_s,
     &        WVC_Row_s, WVC_Quality_Flag_s,
     &        Sigma0_In_Cell_s,
     &        Num_Fore_Inner_s, Num_Fore_Outer_s,
     &        Num_Aft_Inner_s, Num_Aft_Outer_s, K_Polar_s,
     &        Sigma0_Qual_Flag_s, Sigma0_Mode_Flag_s, 
     &        Sigma0_Surface_Flag_s,
     &        MP_Rain_Index_s,NOF_Rain_Index_s,
     &        L_Rain_s,L_Dist_s,Rn_s,Rev_Number_s

      real, parameter :: MISSING = -777.77
      real, parameter :: DEFAULT = 1.7E38

!     -----------------------------------------------------------------
!*    1.  Compute storage index for this 25 km row

      lprints=.false.
      ivisit=ivisit+1
      if(mod(WVC_Row,isample) /= 0) is=1
      if(mod(WVC_Row,isample) == 0) is=2
      if(ivisit /= is) then
 !      Case of previous even row missing
        if(ivisit==2 .and. is==1) then
          ivisit=1  ! reset ivisit
 !      Case of previous odd row missing
        elseif(ivisit==1 .and. is==2) then
          ivisit=0  ! set ivisit to flag value for skipping
          return
        endif
      endif
      if(mod(WVC_Row,isample) == 0) lwrite = .true.

!     -----------------------------------------------------------------
!*    2.  Initialize storage arrays if this is the first visit

      if (is == 1) then

         WVC_Row_Time_s(:) = ' '
         WVC_Lat_s(:,:) = MISSING
         WVC_Lon_s(:,:) = MISSING
         Model_Speed_s(:,:) = MISSING
         Model_Dir_s(:,:) = MISSING
         Wind_Speed_s(:,:,:) = -1.
         Wind_Dir_s(:,:,:) = -1.
         Wind_Speed_Err_s(:,:,:) = 0.
         Wind_Dir_Err_s(:,:,:) = 0.
         Max_Likelihood_Est_s(:,:,:) = 0.
         Sigma0_Lat_s(:,:,:) = 0.
         Sigma0_Lon_s(:,:,:) = 0.
         Sigma0_Azimuth_s(:,:,:) = 0.
         Sigma0_Incidence_s(:,:,:) = 0.
         Sigma0_s(:,:,:) = 0.
         Kp_Alpha_s(:,:,:) = 0.
         Kp_Beta_s(:,:,:) = 0.
         Kp_Gamma_s(:,:,:) = 0.
         Sigma0_Atten_Value_s(:,:,:) = 0.
         Sigma0_Variance_QC_s(:,:,:) = 0.
         WVC_Row_s(:) = 0
         WVC_Quality_Flag_s(:,:) = 0
         Num_Ambigs_s(:,:) = 0
         WVC_Selection_s(:,:) = 0
         Sigma0_In_Cell_s(:,:) = 0
         Num_Fore_Inner_s(:,:) = 0
         Num_Fore_Outer_s(:,:) = 0
         Num_Aft_Inner_s(:,:) = 0
         Num_Aft_Outer_s(:,:) = 0
         K_Polar_s(:,:,:) = 0
         Sigma0_Qual_Flag_s(:,:,:) = 0
         Sigma0_Mode_Flag_s(:,:,:) = 0
         Sigma0_Surface_Flag_s(:,:,:) = 0
         MP_Rain_Index_s(:,:) = 0.
         NOF_Rain_Index_s(:,:) = 0
         L_Rain_s(:,:) = .TRUE.
         L_Dist_s(:,:) = .TRUE.
         Rn_s(:,:) = 0

      end if

!     -----------------------------------------------------------------
!*    3.  Store 25km row

      if (lprints) print*,'Storing WVC_Row is =', WVC_Row, is

      WVC_Row_Time_s(is) = WVC_Row_Time
      WVC_Row_s(is) = WVC_Row
      Rev_Number_s(is) = Rev_Number

      call dist2cone(Num_Ambigs,Wind_Speed,Max_Likelihood_Est,Rn,Ldist)
      Rn_s    (is,:)=Rn   (:)
      L_Dist_s(is,:)=Ldist(:)

      do iwvc=1,nwvc

         WVC_Lat_s(is,iwvc) = WVC_Lat(iwvc)
         WVC_Lon_s(is,iwvc) = WVC_Lon(iwvc)
         Model_Speed_s(is,iwvc) = Model_Speed(iwvc)
         Model_Dir_s(is,iwvc) = Model_Dir(iwvc)
         Sigma0_In_Cell_s(is,iwvc) = Sigma0_In_Cell(iwvc)
         Num_Fore_Inner_s(is,iwvc) = Num_Fore_Inner(iwvc)
         Num_Fore_Outer_s(is,iwvc) = Num_Fore_Outer(iwvc)
         Num_Aft_Inner_s(is,iwvc) = Num_Aft_Inner(iwvc)
         Num_Aft_Outer_s(is,iwvc) = Num_Aft_Outer(iwvc)
         Num_Ambigs_s(is,iwvc) = Num_Ambigs(iwvc)
         WVC_Selection_s(is,iwvc) = WVC_Selection(iwvc)

         do iwind=1,mwind

            Wind_Speed_s(is,iwind,iwvc) = Wind_Speed(iwind,iwvc)
            Wind_Dir_s(is,iwind,iwvc) = Wind_Dir(iwind,iwvc)

         end do

         do ib=1,nb

            Sigma0_Lat_s(is,ib,iwvc) = Sigma0_Lat(ib,iwvc)
            Sigma0_Lon_s(is,ib,iwvc) = Sigma0_Lon(ib,iwvc)
            Sigma0_Azimuth_s(is,ib,iwvc) = Sigma0_Azimuth(ib,iwvc)
            Sigma0_Incidence_s(is,ib,iwvc) = Sigma0_Incidence(ib,iwvc)
            Sigma0_s(is,ib,iwvc) = Sigma0(ib,iwvc)
            Kp_Alpha_s(is,ib,iwvc) = Kp_Alpha(ib,iwvc)
            Kp_Beta_s(is,ib,iwvc) = Kp_Beta(ib,iwvc)
            Kp_Gamma_s(is,ib,iwvc) = Kp_Gamma(ib,iwvc)
            Sigma0_Atten_Value_s(is,ib,iwvc) =
     &       Sigma0_Atten_Value(ib,iwvc)
            K_Polar_s(is,ib,iwvc) = K_Polar(ib,iwvc)
            Sigma0_Qual_Flag_s(is,ib,iwvc) = Sigma0_Qual_Flag(ib,iwvc)
            Sigma0_Mode_Flag_s(is,ib,iwvc) = Sigma0_Mode_Flag(ib,iwvc)
            Sigma0_Surface_Flag_s(is,ib,iwvc) = Sigma0_Surface_Flag(ib,
     &       iwvc)

         end do

C        Calculate and store the rainflag
C          not used at the moment: 
C            Tb_Mean_V(jwvc)
C            Tb_StdDev_H(jwvc)
C            Tb_StdDev_V(jwvc)
C            Num_Tb_H(jwvc)
C            Num_Tb_V(jwvc)
C            Tb_Rain_Rate(jwvc)
C            Tb_Attenuation(jwvc)

         MP_Rain_Index_s (is,iwvc) = MP_Rain_Index (iwvc)
         NOF_Rain_Index_s(is,iwvc) = NOF_Rain_Index(iwvc)

C        Introduce auxilary variables
         xmp=MP_Rain_Index_s(is,iwvc)
         nof=NOF_Rain_Index_s(is,iwvc)

C        If missing, set to maximum value
         if(xmp.eq.MISSING)xmp=1.0
         if(nof.eq.INT(MISSING))nof=250


!*       3.1 Fill rainflag, depending on value of IRAIN_FLAG

c        use JPL   rain flag
         if (IRAIN_FLAG == IFLAG_JPL  ) then
            L_Rain_s(is,iwvc) =BTEST(WVC_Quality_Flag(iwvc),17-14-1)
         endif

c        use JPL  rain flag plus QC on mp_rain
         if (IRAIN_FLAG == IFLAG_JPLSTRICT  ) then
            L_Rain_s(is,iwvc) =BTEST(WVC_Quality_Flag(iwvc),17-14-1)
     &                        .OR. (xmp.gt.xmp_rain_limit)
         endif

c        use KNMI  rain flag
         if (IRAIN_FLAG == IFLAG_KNMI ) then
            L_Rain_s(is,iwvc) = L_Dist_s(is,iwvc)
         endif

c        use ECMWF rain flag
         if (IRAIN_FLAG == IFLAG_ECMWF) then
C           Both rain flags are available:
C           Have lowered this threshold from 40 to 30
            L_Rain_s(is,iwvc) = (nof+200*xmp).gt.30.

C           if nof is not available:
            if(nof.eq.250) L_Rain_s(is,iwvc) = xmp.gt.xmp_rain_limit

C           if xmp is not available:
            if(xmp.eq.1.0) L_Rain_s(is,iwvc) = .TRUE.
         endif

      end do

!     -----------------------------------------------------------------
!*    4.  Process stored 25 km rows

      if (lwrite) then

         skip_wvc(:)=.false.

!     Make sure rows are adjacent

      if(Rev_Number_s(1) /= Rev_Number_s(2)) then
        WRITE(*,*) 'Stored sigma0s are not from the same orbit!!!'
        WRITE(*,*) 'Rev_Number_s(1) Rev_Number_s(2) =', Rev_Number_s(1),
     &   Rev_Number_s(2)

        lwrite=.false.
        ivisit=0
        return
      endif

      if(WVC_Row_s(1) /= WVC_Row_s(2) -1) then
        WRITE(*,*) 'Stored sigma0s are not from consecutive rows!!!'
        WRITE(*,*) 'WVC_Row_s(1) WVC_Row_s(2) =', WVC_Row_s(1),
     &   WVC_Row_s(2)
        if(WVC_Row_s(1) > 1624 .or. WVC_Row_s(2) > 1624) then
          WRITE(*,*) '---- Trouble in paradise ----'
          WRITE(*,*) ' Rev_Number_s      =',Rev_Number_s
          WRITE(*,*) ' WVC_Row_Time_s    =',WVC_Row_Time_s
          WRITE(*,*) ' WVC_Row_s         =',WVC_Row_s
!         WRITE(*,*) ' WVC_Lat_s         =',WVC_Lat_s
!         WRITE(*,*) ' WVC_Lon_s         =',WVC_Lon_s
!         WRITE(*,*) ' WVC_Lon_s         =',WVC_Lon_s
          stop 8888
        endif
        lwrite=.false.
        ivisit=0
        return
      endif

!     Average the WVC_Row_Times (TBD)

!        call ave_WVC_Row_Time
!    i       (is, WVC_Row_Time_s,
!    o       WVC_Row_Time_50km)

!     WVC_Row Number

         WVC_Row_50km = ceiling(float(WVC_Row)/float(isample))
         if (lprints) print*,'Processing WVC_Row_50km is=',WVC_Row_50km,
     &    is

!     Average the WVC_Lats and Lons

!        call ave_WVC_LatLon
!    i       (is, WVC_Lat_s, WVC_Lon_s,
!    o       WVC_Lat_50km, WVC_Lon_50km)

!     Average the Model_Speed and _Dir (TBD)

!        call ave_Model
!    i       (is, Model_Speed_s, Model_Dir_s,
!    o       Model_Speed_50km, Model_Dir_50km)

!!!! for testing BUFR encoding, just use the nearest 25km Model Values
         do iwvc=isample,nwvc,isample
            inew = ceiling(float(iwvc)/float(isample))
            if (Model_Speed(iwvc) > (MISSING+1) ) then
               Model_Speed_50km(inew) = Model_Speed(iwvc)
               Model_Dir_50km(inew) = Model_Dir(iwvc)
            else
               Model_Speed_50km(inew) = DEFAULT
               Model_Dir_50km(inew) = DEFAULT
            endif
         enddo

!     Zero out all ambiguous wind storage

         Num_Ambigs_50km(:) = 0
         WVC_Quality_Flag_50km(:) = 0 
         WVC_Selection_50km(:) = 0  ! this is always missing for 50km QSCAT winds
         Wind_Speed_50km(:,:) = 0.
         Wind_Dir_50km(:,:) = 0.
         Wind_Speed_Err_50km(:,:) = 0.
         Wind_Dir_Err_50km(:,:) = 0.
         Max_Likelihood_Est_50km(:,:) = 0.
         Sat_Motion_50km = 0.  ! Was uninitialized, but should it set to 0. or Sat_motion ?  

!     Store Sigma0 quantities

!     Set 50 km storage arrays to MISSING

         Sigma0_Lat_50km(:,:,:) = MISSING
         Sigma0_Lon_50km(:,:,:) = MISSING
         Sigma0_Azimuth_50km(:,:,:) = MISSING
         Sigma0_Incidence_50km(:,:,:) = MISSING
         Sigma0_50km(:,:,:) = MISSING
         Kp_Alpha_50km(:,:,:) = MISSING
         Kp_Beta_50km(:,:,:) = MISSING
         Kp_Gamma_50km(:,:,:) = MISSING
         Sigma0_Atten_50km(:,:,:) = MISSING
         K_Polar_50km(:,:,:) = MISSING
         Sigma0_Qual_Flag_50km(:,:,:) = MISSING
         Sigma0_Mode_Flag_50km(:,:,:) = MISSING
         Sigma0_Surface_50km(:,:,:) = MISSING
         MP_Rain_50km (:,:) = MISSING
         NOF_Rain_50km(:,:) = INT(MISSING)
         Rn_50km (:,:) = MISSING

!     Initialize sigma0 counters

         ic1 = 0
         ic2 = 0
         ic3 = 0
         ic4 = 0

         do iwvc=1,nwvc

            inew = ceiling(float(iwvc)/float(isample))

C           Determine # rain-contaminated sub cells
            do isav=1,is
              if(L_Rain_s(isav,iwvc)) WVC_Quality_Flag_50km(inew)=
     &                                WVC_Quality_Flag_50km(inew)+1

C             Dirty trick to make QC stricter
              if ((IRAIN_FLAG==IFLAG_JPLSTRICT).AND.
     &           (MOD(WVC_Quality_Flag_50km(inew),8)==1)) 
     &            WVC_Quality_Flag_50km(inew) =
     &            WVC_Quality_Flag_50km(inew) +1
      
              if(L_Dist_s(isav,iwvc)) WVC_Quality_Flag_50km(inew)=
     &                                WVC_Quality_Flag_50km(inew)+8
            enddo


chans  Sometimes Num_*.* =1 and Incidence angle and Sigma0 =0.
chans  Perhaps there is a bug in the filter program.
chans  I'll check that out later. For the time being I do some
chans  additional QC here, in order to correct for that.

            do ib=1,nb

               do isav=1,is

chans             *extra QC and rainflag check*
                  if (Sigma0_Incidence_s(isav,ib,iwvc).eq.0.) cycle
                  if (L_Rain_s(isav,iwvc)) cycle
chans
                  if (ib == 1 .and. Num_Fore_Inner_s(isav,iwvc)>0 ) then

                     ic1 = ic1 + Num_Fore_Inner_s(isav,iwvc)
                     ic = ic1

                  else if (ib == 2 .and. Num_Fore_Outer_s(isav,iwvc)>
     &             0 ) then

                     ic2 = ic2 + Num_Fore_Outer_s(isav,iwvc)
                     ic = ic2

                  else if (ib == 3 .and. Num_Aft_Inner_s(isav,iwvc)>0 ) 
     &             then

                     ic3 = ic3 + Num_Aft_Inner_s(isav,iwvc)
                     ic = ic3

                  else if (ib == 4 .and. Num_Aft_Outer_s(isav,iwvc)>0 ) 
     &             then

                     ic4 = ic4 + Num_Aft_Outer_s(isav,iwvc)
                     ic = ic4

                  else

                     cycle

                  endif

                  Sigma0_Lat_50km(ic,ib,inew) = Sigma0_Lat_s(isav,ib,
     &             iwvc)
                  Sigma0_Lon_50km(ic,ib,inew) = Sigma0_Lon_s(isav,ib,
     &             iwvc)
                  Sigma0_Azimuth_50km(ic,ib,inew) = 
     &             Sigma0_Azimuth_s(isav,ib,iwvc)
                  Sigma0_Incidence_50km(ic,ib,inew) = 
     &             Sigma0_Incidence_s(isav,ib,iwvc)
                  Sigma0_50km(ic,ib,inew) = Sigma0_s(isav,ib,iwvc)
                  Kp_Alpha_50km(ic,ib,inew) = Kp_Alpha_s(isav,ib,iwvc)
                  Kp_Beta_50km(ic,ib,inew) = Kp_Beta_s(isav,ib,iwvc)
                  Kp_Gamma_50km(ic,ib,inew) = Kp_Gamma_s(isav,ib,iwvc)
                  Sigma0_Atten_50km(ic,ib,inew) = 
     &             Sigma0_Atten_Value_s(isav,ib,iwvc)
                  K_Polar_50km(ic,ib,inew) = K_Polar_s(isav,ib,iwvc)
                  Sigma0_Qual_Flag_50km(ic,ib,inew) = 
     &             Sigma0_Qual_Flag_s(isav,ib,iwvc)
                  Sigma0_Mode_Flag_50km(ic,ib,inew) = 
     &             Sigma0_Mode_Flag_s(isav,ib,iwvc)
                  Sigma0_Surface_50km(ic,ib,inew) = 
     &             Sigma0_Surface_Flag_s(isav,ib,iwvc)
C                 mp_bias correction
                  s0_mp_bias(ic,ib,inew)=MP_Rain_Index_s(isav,iwvc)

               end do

            end do

!     Store number of sigma0s

            inext = ceiling(float(iwvc+1)/float(isample))
            if (inext /= inew) then

               Num_Fore_Inner_50km(inew) = ic1
               Num_Fore_Outer_50km(inew) = ic2
               Num_Aft_Inner_50km(inew) = ic3
               Num_Aft_Outer_50km(inew) = ic4

               Sigma0_In_Cell_50km(inew) = ic1 + ic2 + ic3 + ic4

               if (lprints) then

!     Print Sigma0 counts

                 do ii=iwvc-isample+1,iwvc
                    do kk=1,isample
                       write(*,200)'iwvc is nFI nFO nAI nAO =', ii, kk,
     &                   Num_Fore_Inner_s(kk,ii), Num_Fore_Outer_s(kk,
     & ii),
     &                   Num_Aft_Inner_s(kk,ii), Num_Aft_Outer_s(kk,ii)
                    end do
                 end do
!                 write(*,201)'inew    ic1 ic2 ic3 ic4 =',inew,ic1,ic2,ic3,ic4
!                 print*,' '

!     Print Sigma0 lats/lons

                 do ii=iwvc-isample+1,iwvc
                    do jj=1,nb
                       do kk=1,isample
                          write(*,300)'iwvc ib is s0 lat lon =', ii, 
     &                     jj, kk,
     &                          Sigma0_s(kk,jj,ii),Sigma0_Lat_s(kk,jj,
     & ii),Sigma0_Lon_s(kk,jj,ii)
                       end do
                    end do
                 end do
                 print*,' '

 200             format (a, 2i5, 4i2)
 201             format (a,  i5, i7, 3i2)
 300             format (a, 3i3, 3f9.3)
               endif

!     Reset sigma0 counters

               ic1 = 0
               ic2 = 0
               ic3 = 0
               ic4 = 0
            end if
         end do

!     Error check the number of sigma0s

         if (lprints) then

            ioldsum = sum(Sigma0_In_Cell_s,DIM=1)
            write(*,'(a,76(i2))')'ioldsum            =',(ioldsum(ii),ii=
     &       1,nwvc)
            write(*,'(a,38(i4))')'
     &       Sigma0_In_Cell_50km=',(Sigma0_In_Cell_50km(ii),ii=1,nwvc50)

         end if

!        Compute new WVC Lat/Lon from available sigma0s

         do iwvc=1,nwvc50
            call ave_LatLon
     i          ( Sigma0_In_Cell_50km(iwvc),
     i          Sigma0_Lat_50km(1,1,iwvc), Sigma0_Lon_50km(1,1,iwvc),
     o          WVC_Lat_50km(iwvc), WVC_Lon_50km(iwvc), skip_wvc(iwvc) )

!           Change WVC_Lon from (0,360) to (-180,180)

            if (WVC_Lon_50km(iwvc)>180.) WVC_Lon_50km(iwvc)=
     &       WVC_Lon_50km(iwvc) - 360.

!            write(*,*) 'in regroup : WVC_Lat_50km WVC_Lon_50km =',WVC_Lat_50km(iwvc),WVC_Lon_50km(iwvc)

         end do

!        For the time being store MP and NOF

         do iwvc=1,nwvc50
           ic=0
           do krow=1,2
             jwvc=2*(iwvc-1)+krow
             do jrow=1,2
               ic=ic+1
               MP_Rain_50km (ic,iwvc)=MP_Rain_Index_s (jrow,jwvc)
               NOF_Rain_50km(ic,iwvc)=NOF_Rain_Index_s(jrow,jwvc)
               Rn_50km      (ic,iwvc)=Rn_s            (jrow,jwvc)
             enddo
           enddo
         enddo

      else

         return

      end if

      end

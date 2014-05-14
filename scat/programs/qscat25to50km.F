      program qscat25to50km

!
!     PURPOSE:
!
!        Convert 25km QuikSCAT BUFR files to
!        50km BUFR files.
!
!
!     USAGE:
!
!        % qscat25to50km -i infile -o outfile [ -n nmess -s nskip -r rainflag -w windproduct ]
!
!          INPUT :
!
!          -i infile
!               Input file name.  Must be a QSCAT 25km BUFR file.
!
!          -n nmess
!               Number of input BUFR messages to convert.  Default is convert
!               the first 20000 BUFR messages in the input file.
!
!          -s nskip
!               Number of input BUFR messages to skip before encoding. Default
!               is nskip=0.
!
!          -r rainflag
!             ecmwf_flag : based on xmp plus nof
!             knmi_flag  : based on KNMI distance to cone
!             jpl_flag   : based on jpl flag
!             jpl_strict : based on jpl plus xmp
!             <any other>: make implicit choice from QuikSCAT stream
!          -w windproduct
!               select nature of output wind product
!               <default> : non-neutral wind
!               neutral   : equivalent neutral
!          -b spbiasfile
!               file for bias corrections in wind speed
!               if omitted, no bias file is used
!          -u bufr_subtype
!               output BUFR subtype
!               if omitted, value of 137 is used
!
!          OUTPUT :
!
!          -o outfile
!               Output file to which BUFR messages are written.
!
!
!     METHOD:
!
!     0.  Define constants and defaults
!     1.  Process command line args
!     2.  Read 25 km BUFR file
!     3.  Reorganize into 50 km bins
!     4.  Retrieve 50 km winds
!     5.  Write out 50 km BUFR files
!     6.  Clean up/Close files
!     7.  Fini
!
!
!     EXTERNALS.
!
!          call getarg                  |  system routine
!          call read_qscat25kmbufr      |  from AER
!          call regroup                 |  from AER
!          call invert50                |  from KNMI/AER
!          call write_50kmbufr          |  from AER
!
!
!     LANGUAGE: f90
!
!
!     Reference.
!
!          SeaWinds Processing and Analysis Center (SeaPAC),
!          Level 2A Data Software Interface Specification,
!          QuikSCAT Era.
!
!          Barry Weiss, May 1999, JPL D-16078
!
!          SeaWinds Processing and Analysis Center (SeaPAC),
!          Level 2B Data Software Interface Specification,
!          QuikSCAT Era.
!
!          Barry Weiss, May 1999, JPL D-16079
!
!
!     Author.
!
!          M. Leidner    *AER*       09/06/99
!
!
!     Modifications.

!
!          H. Hersbach   *ECMWF*          September 2007
!             Adaptation rainflag for new QuikSCAT product
!          C. Payan      *Meteo France*   November 2007
!             rainflag choice by argument in command line (crainflag)
!          H. Hersbach   *ECMWF*          April 2008
!          add switch for delivered wind product
!          H. Hersbach   *ECMWF*          March 2009
!          add switch for external wind-speed correction file
!          F. Guillaume  *Meteo France*   November 2009
!              check for memory allocation
!          H. Hersbach   *ECMWF*          December 2009
!          fix neutral wind corrections
!     -----------------------------------------------------------------

      USE QINVERT
      USE QRAIN
      USE LOCAL_TRAFOS

      implicit none

!     Command line arguments

      character *2   :: switch
      character *6   :: carg
      character *256 :: infile, outfile, crainflag, windproduct, 
     +                  spbiasfile
      character *80  :: clheader
      integer :: j, narg, nmess, nskip
      logical :: okargs

!     Sampling interval for rebinning 25 km data
!          isample=2 => output 50 km winds
!          isample=4 => output 100 km winds (not implemented yet)
      integer, parameter :: isample=2

!     QSCAT MGDR Data Storage Arrays (25km)
!     NumberWindVectorCells, NumberBeams, MaximumWINDs
      integer, parameter :: nwvc=76
      integer, parameter :: nb=4
      integer, parameter :: mwind=4

      integer:: nr(0:4,2),noskip,skip,iqc,i

      character *24 :: WVC_Row_Time

      real ::       Cross_Track_Res,  Along_Track_Res

      real, dimension(nwvc) ::
     &              WVC_Lat, WVC_Lon, Model_Speed, Model_Dir,
     &              MP_Rain_Index,
     &              Tb_Mean_H,
     &              Tb_Mean_V,
     &              Tb_StdDev_H,
     &              Tb_StdDev_V,
     &              Tb_Rain_Rate,
     &              Tb_Attenuation

      real, dimension(mwind,nwvc) ::
     &              Wind_Speed, Wind_Dir,
     &              Wind_Speed_Err, Wind_Dir_Err,
     &              Max_Likelihood_Est

      real, dimension(nb,nwvc) ::
     &              Sigma0_Lat, Sigma0_Lon,
     &              Sigma0_Azimuth, Sigma0_Incidence,
     &              Sigma0, Kp_Alpha, Kp_Beta,
     &              Kp_Gamma, Sigma0_Atten_Value
!    &              Sigma0_Variance_QC

      integer ::    Rev_Number, WVC_Row, Satellite_ID, Instrument_ID,
     &              GMF_ID, Software_ID, Ibufr_Subtype

      integer, dimension(nwvc) ::
     &              WVC_Quality_Flag, WVC_Selection,
     &              WVC_Col, Num_Ambigs,
     &              Sigma0_In_Cell, Num_Fore_Inner,
     &              Num_Fore_Outer, Num_Aft_Inner,
     &              Num_Aft_Outer,
     &              NOF_Rain_Index,
     &              Num_Tb_H,
     &              Num_Tb_V

      integer, dimension(nb,nwvc) ::
     &              Sigma0_Surface_Flag,
     &              Sigma0_Qual_Flag,
     &              Sigma0_Mode_Flag,
     &              K_Polar

!    Handling of bias corrections in wind speed
      logical          :: lspeed_biascor
      integer          :: nspeed_biascor, iusp, isp
      real             :: dspeed_biascor, xfr
      real,allocatable ::
     &               qscat_speed_biascor(:)

!     50 km QSCAT data
      integer, parameter :: ms0=4

      character *24 :: WVC_Row_Time_50km

      real ::       Sat_Motion_50km, Cross_Track_Res_50km,
     &              Along_Track_Res_50km

      real, dimension(nwvcr) ::
     &              WVC_Lat_50km, WVC_Lon_50km,
     &              Model_Speed_50km, Model_Dir_50km

      real, dimension(ms0,nb,nwvcr) ::
     &              Sigma0_Lat_50km, Sigma0_Lon_50km,
     &              Sigma0_Azimuth_50km, Sigma0_Incidence_50km,
     &              Sigma0_50km, Kp_Alpha_50km, Kp_Beta_50km,
     &              Kp_Gamma_50km, Sigma0_Atten_50km
!    &              Sigma0_Variance_QC_50km

      real, dimension(mwind,nwvcr) ::
     &              Wind_Speed_50km, Wind_Dir_50km,
     &              Wind_Speed_Err_50km,  Wind_Dir_Err_50km,
     &              Max_Likelihood_Est_50km

      real   , dimension(ms0,nwvcr) ::  MP_Rain_50km
      integer, dimension(ms0,nwvcr) :: NOF_Rain_50km
      real   , dimension(ms0,nwvcr) ::  Rn_50km

!     unchanged from 25 to new resolution: Rev_Number, Satellite_ID,
!                              Instrument_ID, GMF_ID, Software_ID

      integer, dimension(nwvcr) ::
     &              WVC_Quality_Flag_50km, WVC_Selection_50km,
     &              WVC_Col_50km, Num_Ambigs_50km,
     &              Sigma0_In_Cell_50km, Num_Fore_Inner_50km,
     &              Num_Fore_Outer_50km, Num_Aft_Inner_50km,
     &              Num_Aft_Outer_50km

      integer, dimension(ms0,nb,nwvcr) ::
     &              Sigma0_Surface_50km,
     &              Sigma0_Qual_Flag_50km,
     &              Sigma0_Mode_Flag_50km,
     &              K_Polar_50km

!     Interface with INVERT50 routine
      integer :: iwvc, ib, is0, ns0wind
      logical :: lland, lice, llmap, lamap
      integer :: ipland, ipice, iplandmap, ipattenmap

!     Counters, local variables
!     n               - counter; number of input BUFR messages read
      integer :: n, ivisit, ncolloc
      logical :: lwrite, leof
      logical :: vprint, vwrite
      integer :: vout, iwind, iold, wout, iclosest, jrow, jcel
      integer :: njpl, isel
      real    :: dir, del, del_dir, del_spd, sum_del_spd, sum_del_dir, 
     & pi, dtr
      real    :: sum_jpl_u, sum_jpl_v, jpl_uave, jpl_vave, jpl_spd, 
     & jpl_dir
      real    :: usel, vsel
      logical, dimension(nwvcr) :: skip_wvc
      integer :: nmessout, nsubout

      real, dimension(isample,mwind,nwvc) ::
     &              Wind_Speed_s, Wind_Dir_s

      integer, dimension(isample,nwvc) ::
     &              Num_Ambigs_s, WVC_Selection_s

      real, dimension(isample,nwvc) ::
     &              Model_Speed_s, Model_Dir_s

      real    DEFAULT, MISSING
      parameter(DEFAULT = 1.7E38, MISSING=-777.77)

!     to check memory allocation
      integer :: iretalloc

!     Chans
!     Dummy variables for some arguments of read_qscat25kmbufr
!     that are not used in this program

      integer, parameter :: JBUFL=20000
      integer time_to_edge, KBUFL, KBUFF(JBUFL)
      logical lrainybufr

      real    bias(nwvcr),ws
      integer nsigma,isol

!     -----------------------------------------------------------------


!*    0.  Define constants and defaults

      nmess=20000
      nskip=0
      crainflag="implicit" ! must be no-empty for NEC, else some troubles with running
      windproduct="implicit" ! must be no-empty for NEC, else some troubles with running
      spbiasfile="implicit" ! must be no-empty for NEC, else some troubles with running
      lspeed_biascor=.false.
      ivisit=0
      inclination=98.6
      Cross_Track_Res_50km=50000.
      Along_Track_Res_50km=50000.
      KBEGI = -1
      vprint=.false.    ! verify prints written to ``retr.txt''
      vwrite=.false.    ! binary file of colocations written to ``scatter25-50''
      leof=.false.      ! local flag indicating if End Of File has been reached or not
      sum_del_spd = 0.
      sum_del_dir = 0.
      ncolloc = 0
      nmessout=0
      nsubout=0
      norain=0
      nrain=0
      nland=0
      nrange=0
      nice=0
      nmiss=0
      nvonly=0
      nrain50=0
      norain50=0
      noceanr50=0
      nocean50=0
      pi=4*atan(1.)
      dtr=pi/180.
      nr(:,:)=0
      noskip=0
      skip=0
      Ibufr_Subtype=137

!*    0.1  Read in AER Tb_rainflag and Tb_attenuation (if used)

      laer_rain=.false. 

      if (laer_rain) then
        call read_tb_rainflag
      endif

!*    0.2  Define JPL rain flag limits (used in regroup)

      XMP_RAIN_LIMIT=0.1
      NOF_RAIN_LIMIT=20


!     Open output file for wind retrieval diagnostic prints

      if (vprint) then
         vout=80
         open (unit=vout, file='retr.txt', form='formatted')
      endif

      if (vwrite) then
         wout=81
         open (unit=wout, file='scatter25-50', form='unformatted')
      endif

!     -----------------------------------------------------------------
!*    1.  Process command line args

      narg = COMMAND_ARGUMENT_COUNT()
      okargs=narg.ge.4 .and. narg.le.12
      if (okargs) then
         j=1
 100     if (j.le.narg) then
            call getarg(j,switch)
            if(switch.eq.'-i' .and. j.lt.narg) then
               call getarg(j+1,infile)
               j=j+2
            elseif(switch.eq.'-o' .and. j.lt.narg) then
               call getarg(j+1,outfile)
               j=j+2
            elseif(switch.eq.'-n' .and. j.lt.narg) then
               call getarg(j+1,carg)
               read (carg,'(i6)') nmess
               j=j+2
            elseif(switch.eq.'-s' .and. j.lt.narg) then
               call getarg(j+1,carg)
               read (carg,'(i6)') nskip
               j=j+2
            elseif(switch.eq.'-w' .and. j.lt.narg) then
               call getarg(j+1,windproduct)
               j=j+2
            elseif(switch.eq.'-r' .and. j.lt.narg) then
               call getarg(j+1,crainflag)
               j=j+2
            elseif(switch.eq.'-b' .and. j.lt.narg) then
               lspeed_biascor=.true.
               call getarg(j+1,spbiasfile)
               j=j+2
            elseif(switch.eq.'-u' .and. j.lt.narg) then
               call getarg(j+1,carg)
               read (carg,'(i6)') Ibufr_Subtype
               j=j+2
            else
               okargs=.false.
               j=narg+1
            endif
            go to 100
         endif
      endif

      if(trim(windproduct).ne."neutral")windproduct="non-neutral"

      if (.not.okargs) then
         write (*,*) 'Usage -- qscat25to50km -i infile -o outfile ',
     &    ' [ -n nmess -s nskip -r rainflag',
     &    ' -w windproduct -b spbiasfile ]'
         stop 'Improper command line usage.'
      end if

!     -----------------------------------------------------------------
!*    1.1  Initialize speed-bias correction array

      if (lspeed_biascor) then

         iusp=222
         open (unit=iusp, file=spbiasfile, form='formatted')

!        Read header info
         do n=1,6
            read(iusp,'(A)')clheader
            write(*  ,'(A)')clheader
         enddo
 
!        Determine dimensions
         read(iusp,'(I5,F10.3)')nspeed_biascor,dspeed_biascor
         write(*,*)"Number of speed bins and increment: ",
     +               nspeed_biascor,dspeed_biascor
         if(nspeed_biascor<0 )  stop 'nspeed_biascor < 0'
         if(dspeed_biascor<0.0) stop 'dspeed_biascor < 0'

         allocate(qscat_speed_biascor(0:nspeed_biascor),STAT=iretalloc)
         IF (iretalloc /= 0) THEN
            STOP 'Cannot allocate memory for qscat_speed_biascor'
         ENDIF
         qscat_speed_biascor(:)=0.0

         do n=0,nspeed_biascor
            read(iusp,'(I5,F10.3)')isp,qscat_speed_biascor(n)
            write(*,*)"speed bin, correction: ",
     +                 isp,qscat_speed_biascor(n)
            if (n/=isp) stop 'incorrect order in speed bias file'
         enddo

         close(iusp)

      endif

!     -----------------------------------------------------------------
!*    2.  Read 25 km BUFR file

      write(*,*) 'Beginning QuikSCAT 50 km wind retrieval...'
      do n=1,nskip+nmess

         call read_qscat25kmbufr
     i        ( infile, n, nskip, nmess,
     o        WVC_Row_Time, Rev_Number, WVC_Row,
     o        WVC_Lat, WVC_Lon, WVC_Quality_Flag,
     o        Model_Speed, Model_Dir, Num_Ambigs,
     o        Wind_Speed, Wind_Dir, Wind_Speed_Err, Wind_Dir_Err,
     o        Max_Likelihood_Est, WVC_Selection,
     o        Sigma0_In_Cell, Sigma0_Lat, Sigma0_Lon,
     o        Sigma0_Azimuth, Sigma0_Incidence,
     o        Sigma0, Kp_Alpha, Kp_Beta, Kp_Gamma,
     o        Sigma0_Atten_Value, Sigma0_Qual_Flag,
     o        Sigma0_Mode_Flag, Sigma0_Surface_Flag,
     o     MP_Rain_Index,
     o     NOF_Rain_Index,
     o     Tb_Mean_H,
     o     Tb_Mean_V,
     o     Tb_StdDev_H,
     o     Tb_StdDev_V,
     o     Num_Tb_H,
     o     Num_Tb_V, 
     o     Tb_Rain_Rate,
     o     Tb_Attenuation,
     o        Satellite_ID, Instrument_ID,
     o        Cross_Track_Res, Along_Track_Res,
     o        WVC_Col, GMF_ID, Software_ID,
     o        Num_Fore_Inner, Num_Fore_Outer,
     o        Num_Aft_Inner, Num_Aft_Outer,
     o        K_Polar, time_to_edge,
     o        lrainybufr,KBUFL, KBUFF, leof )

!     -----------------------------------------------------------------
!*    2.1  Select the rain flag (JPL, JPLSTRICT KNMI, or ECMWF)

         IRAIN_FLAG=-1
         IF(TRIM(CRAINFLAG)=="jpl_flag"  ) IRAIN_FLAG=IFLAG_JPL
         IF(TRIM(CRAINFLAG)=="jpl_strict") IRAIN_FLAG=IFLAG_JPLSTRICT
         IF(TRIM(CRAINFLAG)=="ecmwf_flag") IRAIN_FLAG=IFLAG_ECMWF
         IF(TRIM(CRAINFLAG)=="knmi_flag" ) IRAIN_FLAG=IFLAG_KNMI

!        Implicit
         IF(IRAIN_FLAG == -1) THEN
!           For newly processed data            (End 2007 onwards)
            IRAIN_FLAG=IFLAG_JPL

!           For Rainy BUFR, original processing (24 Feb 2000 - End 2007)
            IF(GMF_ID == 5 .OR. GMF_ID == 7) 
     &      IRAIN_FLAG=IFLAG_ECMWF

!           For Non-Rainy BUFR format           (before 24 Feb 2000)
            IF(.NOT.LRAINYBUFR)
     &      IRAIN_FLAG=IFLAG_KNMI
         ENDIF


         if (leof) exit
         if (n <= nskip) cycle

!     -----------------------------------------------------------------
!*    3.  Reorganize into 50 km bins

         lwrite = .false.

         call regroup
     i        ( WVC_Row_Time, Rev_Number, WVC_Row, WVC_Lat, WVC_Lon,
     i        WVC_Quality_Flag, Model_Speed, Model_Dir, Num_Ambigs,
     i        Wind_Speed, Wind_Dir, Wind_Speed_Err, Wind_Dir_Err,
     i        Max_Likelihood_Est, WVC_Selection, Sigma0_In_Cell,
     i        Sigma0_Lat, Sigma0_Lon, Sigma0_Azimuth, Sigma0_Incidence,
     i        Sigma0, Kp_Alpha, Kp_Beta, Kp_Gamma, Sigma0_Atten_Value,
     i        Sigma0_Qual_Flag, Sigma0_Mode_Flag, Sigma0_Surface_Flag,
     i        Num_Fore_Inner, Num_Fore_Outer, Num_Aft_Inner,
     i        Num_Aft_Outer, K_Polar, MP_Rain_Index,NOF_Rain_Index,
     i        Tb_Mean_H, Tb_Mean_V, Tb_StdDev_H, Tb_StdDev_V,
     i        Num_Tb_H, Num_Tb_V, Tb_Rain_Rate, Tb_Attenuation,
     o        WVC_Row_Time_50km, WVC_Row_50km, WVC_Lat_50km,
     &        WVC_Lon_50km,
     o        WVC_Quality_Flag_50km, Model_Speed_50km, Model_Dir_50km,
     &        Num_Ambigs_50km,
     o        Wind_Speed_50km, Wind_Dir_50km, Wind_Speed_Err_50km,
     &        Wind_Dir_Err_50km,
     o        Max_Likelihood_Est_50km, WVC_Selection_50km,
     &        Sigma0_In_Cell_50km,
     o        Sigma0_Lat_50km, Sigma0_Lon_50km, Sigma0_Azimuth_50km,
     &        Sigma0_Incidence_50km,
     o        Sigma0_50km, Kp_Alpha_50km, Kp_Beta_50km, Kp_Gamma_50km,
     &        Sigma0_Atten_50km,
     o        Sigma0_Qual_Flag_50km, Sigma0_Mode_Flag_50km,
     &        Sigma0_Surface_50km,
     o        WVC_Col_50km,
     o        Sat_Motion_50km, Num_Fore_Inner_50km,Num_Fore_Outer_50km,
     &        Num_Aft_Inner_50km, Num_Aft_Outer_50km, K_Polar_50km,
     o        MP_Rain_50km,NOF_Rain_50km,Rn_50km,skip_wvc,lwrite,ivisit,
     o        Wind_Speed_s, Wind_Dir_s, Num_Ambigs_s, WVC_Selection_s,
     &        Model_Speed_s, Model_Dir_s )

         if(.not.lwrite) cycle
         if(ivisit==0) cycle

!     -----------------------------------------------------------------
!*    4.  Retrieve 50 km winds

!     4.1  Assign 50 km QSCAT sigma0 information to Inversion/QC common block arrays

!     4.1.1  Set INVERT50 common block arrays to missing

         s0(:,:,:)       = DEFAULT
         Theta(:,:,:)    = DEFAULT
         Azimuth(:,:,:)  = DEFAULT
         s0_usable(:,:,:)= 1
         ka(:,:,:)       = DEFAULT
         kb(:,:,:)       = DEFAULT
         kc(:,:,:)       = DEFAULT

!     4.1.2  Fill INVERT50 common block arrays where data exists

         do iwvc = 1,nwvcr
            ns0wind=0
            do ib = 1,nb
               do is0 = 1,ms0

!            Skip missing values

                  if ( Sigma0_50km(is0,ib,iwvc) < (MISSING+1.)) cycle
                  if ( Kp_alpha_50km(is0,ib,iwvc) < (MISSING+1.)) cycle
                  if ( Kp_Beta_50km(is0,ib,iwvc) < (MISSING+1.)) cycle
                  if ( Kp_gamma_50km(is0,ib,iwvc) < (MISSING+1.)) cycle


!            Skip values over/near land and ice

                  ipland = 1
                  ipice = 2
                  iplandmap = 11
                  ipattenmap = 12
                  lland = BTEST(Sigma0_Surface_50km(is0,ib,iwvc),17-
     &             ipland-1)
                  lice = BTEST(Sigma0_Surface_50km(is0,ib,iwvc),17-
     &             ipice-1)
                  llmap = BTEST(Sigma0_Surface_50km(is0,ib,iwvc),17-
     &             iplandmap-1)
                  lamap = BTEST(Sigma0_Surface_50km(is0,ib,iwvc),17-
     &             ipattenmap-1)
!                  write(*,'(3(a,i2),4(a,L1),17(1x,L1))')'iwvc ',iwvc,' ib ',ib,' is0 ', is0,
!     &             ' LLAND=',lland,' LICE=',lice,' LLLMAP=',llmap,' LAMAP=',lamap,
!     &             (BTEST(Sigma0_Surface_50km(is0,ib,iwvc),ip), ip=1,17)
                  if(lland .or. lice .or. llmap .or. lamap) cycle


                  ns0wind= ns0wind + 1
                  Theta(is0,ib,iwvc) = Sigma0_Incidence_50km(is0,ib,
     &             iwvc)
                  Azimuth(is0,ib,iwvc) = Sigma0_Azimuth_50km(is0,ib,
     &             iwvc)
                  s0_usable(is0,ib,iwvc) = 0
                  ka(is0,ib,iwvc) = Kp_Alpha_50km(is0,ib,iwvc)
                  kb(is0,ib,iwvc) = Kp_Beta_50km(is0,ib,iwvc)
                  kc(is0,ib,iwvc) = 10**(Kp_Gamma_50km(is0,ib,iwvc)/10.)

!                 ADD ATMOS ATTEN TO SIGMA0's

                  s0(is0,ib,iwvc) = Sigma0_50km(is0,ib,iwvc)+(1./
     &             cos(dtr*Theta(is0,ib,iwvc)))*
     &             Sigma0_Atten_50km(is0,ib,iwvc)

!                 CONVERT SIGMA0 FROM dB TO NATURAL UNITS
                  s0(is0,ib,iwvc) = 10**(s0(is0,ib,iwvc)/10.)

               enddo
            enddo

         enddo

!     4.3  Perform wind retrieval

         call invert50

C     OUTPUTS FROM INVERT50 --
C        wspd( 4,38 )     : Wind speeds
C        wdir( 4,38 )     : Wind directions
C        wdist( 4,38 )    : Distance of triplet to cone surface
C        wdist_ex( 4,38 ) : Expected Distance of triplet to cone surface (QC)
c        waz( 38 )        : Satellite track direction calculated from s0 azimuths for each WVC
c        nWsolval( 38 )   : Number of ambiguous winds per WVC
c        wfg( 38 )        : Wind speed first guess based on the bias term

C     4.3.1 Perform bias corrections on the retrieved winds:
C
         do iwvc=1,nwvcr
            bias(iwvc)=0.0
            nsigma=0
            do ib = 1,nb
              do is0 = 1,ms0
                if(s0_usable(is0,ib,iwvc).NE.0)cycle
                if(s0_mp_bias(is0,ib,iwvc).EQ.MISSING)cycle
                nsigma=nsigma+1
                bias(iwvc)=bias(iwvc)+20.0*s0_mp_bias(is0,ib,iwvc)
              enddo
            enddo
            if(nsigma.gt.0)bias(iwvc)=min(bias(iwvc)/nsigma,2.5)

            if(abs(bias(iwvc)).gt.10.)
     +      write(*,*)'bias:',bias(iwvc),nsigma,iwvc,
     +                        minval(s0_mp_bias(:,:,iwvc))

            do isol=1,nWsolval(iwvc)
               if(lspeed_biascor) then
                  ws = wspd(isol,iwvc)

!                 Linear interpolation, lower part
                  xfr= (ws/dspeed_biascor)
                  isp= int(xfr)
                  xfr= xfr-isp 
                  isp= max(0,min(isp,nspeed_biascor))
                  ws = ws+qscat_speed_biascor(isp)*(1.0-xfr)
!                                       upper part
                  isp= isp+1
                  isp= max(0,min(isp,nspeed_biascor))
                  ws = ws+qscat_speed_biascor(isp)*xfr

                  if(trim(windproduct)=="neutral")
     +            ws = ws+0.2
                  wspd(isol,iwvc)=max(0.2,ws-bias(iwvc))
               else
                  ws=0.96*wspd(isol,iwvc)-bias(iwvc)
                  if(trim(windproduct)=="neutral") 
     +            ws = ws + 0.2
                  wspd(isol,iwvc)=max(0.2,ws-max(ws-19.,0.)*0.2)
               endif
            enddo
         enddo

!     4.4  Store retrieved winds in 50 km arrays

         Num_Ambigs_50km(:) = nWsolval(:)
         WVC_Selection_50km(:) = 0
         Wind_Speed_50km(:,:) = wspd(:,:)
         Wind_Dir_50km(:,:)   = wdir(:,:)
         Wind_Speed_Err_50km(:,:) = DEFAULT ! ?
         Wind_Dir_Err_50km(:,:) = DEFAULT ! ?
         Max_Likelihood_Est_50km(:,:) = wdist(:,:)

!        WRITE(*,'(a)') 
!    &    '  number of winds retrieved --'
!        WRITE(*,'(2x,38(i1,1x))') (Num_Ambigs_50km(iwvc),iwvc=1,nwvcr)

!!!!!    At this point, JPL wind directions are METEOROLOGICAL and 
!!!!!    locally retrieved wind directions are OCEANOGRAPHIC

!   4.5  Change Retrieved Wind Dir from (-180,180) to (0,360), 
!        and from OCENOGRAPHIC to METEOROLOGICAL

         do iwvc=1,nwvcr
            do iwind=1,Num_Ambigs_50km(iwvc)
               Wind_Dir_50km(iwind,iwvc) = mod(Wind_Dir_50km(iwind,
     &          iwvc)+180.,360.)

            end do
            if(Num_Ambigs_50km(iwvc) <= 0) skip_wvc(iwvc) = .true.

            if(.not.skip_wvc(iwvc))then
              noskip=noskip+1

c             if(iwvc.le.4.or.iwvc.ge.nwvcr-4) cycle
!             COUNT RAIN CONTAMINATED OCEAN POINTS
              iqc=ibits(WVC_Quality_Flag_50km(iwvc),0,3)
              nr(iqc,1)=nr(iqc,1)+1

              if(iqc.le.1) then
                 nocean50=nocean50+1
              else
                 noceanr50=noceanr50+1
              endif

!             Distance to cone flags:
              iqc=ibits(WVC_Quality_Flag_50km(iwvc),3,3)
              nr(iqc,2)=nr(iqc,2)+1

            else
               skip=skip+1
            endif

         end do

!     4.6 Diagnostic prints of wind retrieval

         wvc_vloop : do iwvc=1,nwvcr
            iold = iwvc*isample-(isample-1)

            if (vprint)
     &       write (vout,500) WVC_Row-1, iold,   Num_Ambigs_s(1,iold  ),
     &                        WVC_Row-1, iold+1, Num_Ambigs_s(1,iold+1),
     &                        WVC_Row  , iold,   Num_Ambigs_s(2,iold  ),
     &                        WVC_Row  , iold+1, Num_Ambigs_s(2,iold+1),
     &                        WVC_Row_50km,iwvc, Num_Ambigs_50km(iwvc)

!           Are there any 50km ambiguites?

            if (Num_Ambigs_50km(iwvc) == 0) cycle

!           Find average wind speed and direction of selected JPL ambiguities

            sum_jpl_u = 0.
            sum_jpl_v = 0.
            njpl = 0
            row_loop : do jrow=1,isample
               cel_loop : do jcel=iold,iold+1

                  if (Num_Ambigs_s(jrow,jcel) > 1) then
                     isel = WVC_Selection_s(jrow,jcel)

                     usel= ucom(Wind_Dir_s(jrow,isel,jcel),
     &                          Wind_Speed_s(jrow,isel,jcel))
                     vsel= vcom(Wind_Dir_s(jrow,isel,jcel),
     &                          Wind_Speed_s(jrow,isel,jcel))

                     sum_jpl_u = sum_jpl_u + usel
                     sum_jpl_v = sum_jpl_v + vsel
                     njpl = njpl + 1
                  endif

               end do cel_loop
            end do row_loop

!           Were there any JPL ambiguites to average?

            if (njpl == 0) cycle

            jpl_uave = sum_jpl_u/njpl
            jpl_vave = sum_jpl_v/njpl

            jpl_spd = uv2ff(jpl_uave, jpl_vave)
            jpl_dir = uv2dd(jpl_uave, jpl_vave)


!           Find local ambiguity closest in direction to average
!           of JPL selected ambiguities

            if ( Num_Ambigs_50km(iwvc) > 1 ) then

               iclosest=999
               del_dir=999.
               do iwind=1,Num_Ambigs_50km(iwvc)
                  dir=Wind_Dir_50km(iwind,iwvc)
                  del=dir-jpl_dir
                  if (del>180.) del=del-360.
                  if (del<-180.) del=del+360.

!                  write (vout,*) ' iwind del =',iwind,del

                  if (abs(del)<abs(del_dir)) then
                     del_dir=del
                     del_spd=Wind_Speed_50km(iwind,iwvc)-jpl_spd
                     iclosest=iwind
                  end if
               enddo
            end if

!           Did we find a ``closest'' ambiguity?

            if (iclosest > mwind) cycle

               if (vprint .and. abs(del_spd) > 3.) 
     &          write(vout,*) '!!!!! n iwvc del_spd=', n,iwvc,del_spd

!              Write the results to the output file

               if (vprint) then
                  row_loop_dir : do jrow=1,isample
                     cel_loop_dir : do jcel=iold,iold+1
                        if (Num_Ambigs_s(jrow,jcel) > 1) then
                           isel = WVC_Selection_s(jrow,jcel)
                           write (vout,501) (Wind_Dir_s(jrow,iwind,
     &                      jcel),
     &                      iwind=1,mwind), Wind_Dir_s(jrow,isel,jcel)
!    &                      iwind=1,Num_Ambigs_s(jrow,jcel)), Wind_Dir_s(jrow,isel,jcel)
                        end if
                     end do cel_loop_dir
                  end do row_loop_dir
                  write (vout,601) (Wind_Dir_50km(iwind,iwvc),   iwind=
     &             1,Num_Ambigs_50km(iwvc))
                  row_loop_spd : do jrow=1,isample
                     cel_loop_spd : do jcel=iold,iold+1
                        if (Num_Ambigs_s(jrow,jcel) > 1) then
                           isel = WVC_Selection_s(jrow,jcel)
                           write (vout,502) (Wind_Speed_s(jrow,iwind,
     &                      jcel),
     &                      iwind=1,mwind),Wind_Speed_s(jrow,isel,jcel)
                        end if
                     end do cel_loop_spd
                  end do row_loop_spd
                  write (vout,602) (Wind_Speed_50km(iwind,iwvc), iwind=
     &             1,Num_Ambigs_50km(iwvc))
               endif

               if (iclosest<999) then
                  if (vprint) write(vout,700) jpl_spd, jpl_dir,
     &             Wind_Speed_50km(iclosest,iwvc),
     &             Wind_Dir_50km(iclosest,iwvc),
     &             del_spd,del_dir

                  sum_del_spd = sum_del_spd + del_spd
                  sum_del_dir = sum_del_dir + del_dir
               else
                  write(*,*) 'Could not find closest ambiguity...'
                  stop
               endif

!      Convert JPL and locally retrived wind directions to meteorological convention
!      before writing out

!              dir_local =  [TBD]

!     4.7  Write out wind speed and direction info for scatter plots

!          lat, lon, y-speed, y-direction, x-speed, x-direction

               if (vwrite) then
                 write(wout) WVC_Lat_50km(iwvc), WVC_Lon_50km(iwvc),
     &            Wind_Speed_50km(iclosest,iwvc), 
     &            Wind_Dir_50km(iclosest,iwvc),
     &            jpl_spd, jpl_dir

               endif
               ncolloc = ncolloc + 1

         end do wvc_vloop

!     Format statements

 500  format(/'25km row',i4,'  25km wvc',i3,'  namb',i2,/
     &        '25km row',i4,'  25km wvc',i3,'  namb',i2,/
     &        '25km row',i4,'  25km wvc',i3,'  namb',i2,/
     &        '25km row',i4,'  25km wvc',i3,'  namb',i2,/
     &        '50km row',i4,'  50km wvc',i3,'  namb',i2)
 501  format(5x,'25km wdir         ',4f6.1,'   selected: ',f6.1)
 601  format(5x,'50km wdir         ',4f6.1)
 502  format(5x,'25km wspd         ',4f6.1,'   selected: ',f6.1)
 602  format(5x,'50km wspd         ',4f6.1)
 700  format(5x,'ave 25km selected ',2f6.1,/
     &       5x,'closest 50km      ',2f6.1,/
     &       5x,'difference        ',2f6.1)

!     -----------------------------------------------------------------
!*    5.  Write out 50 km BUFR files

!    WARNING....temporarily passing WVC_Row_Time instead of WVC_Row_Time_50km.
!    subroutine ave_WVC_Row_Time has not been written yet.

         call write_50kmbufr
     i     ( outfile, skip_wvc,
     i     Rev_Number, Satellite_ID, Instrument_ID, GMF_ID, Software_ID,
     i     Ibufr_Subtype,
     i     WVC_Row_Time, WVC_Row_50km, WVC_Lat_50km, WVC_Lon_50km,
     i     WVC_Quality_Flag_50km, Model_Speed_50km, Model_Dir_50km,
     &     Num_Ambigs_50km,
     i     Wind_Speed_50km, Wind_Dir_50km, Wind_Speed_Err_50km,
     &     Wind_Dir_Err_50km,
     i     Max_Likelihood_Est_50km, WVC_Selection_50km,
     &     Sigma0_In_Cell_50km,
     i     Sigma0_Lat_50km, Sigma0_Lon_50km, Sigma0_Azimuth_50km,
     &     Sigma0_Incidence_50km,
     i     Sigma0_50km, Kp_Alpha_50km, Kp_Beta_50km, Kp_Gamma_50km,
     &     Sigma0_Atten_50km,
     i     Sigma0_Qual_Flag_50km, Sigma0_Mode_Flag_50km,
     &     Sigma0_Surface_50km,
     i     WVC_Col_50km,
     i     Sat_Motion_50km, Num_Fore_Inner_50km,
     &     Num_Fore_Outer_50km, Num_Aft_Inner_50km,
     i     Num_Aft_Outer_50km, K_Polar_50km, Cross_Track_Res_50km,
     &     Along_Track_Res_50km,
     &     MP_Rain_50km,NOF_Rain_50km,bias,Rn_50km,
     o     nmessout, nsubout )

!        Reset ivisit counter for next pair of 25km input WVC rows
           ivisit=0

      enddo
!     END OF LOOP OVER BUFR MESSAGES.


!     Collocation statistics for 25 and 50 km QuikSCAT winds

      write(*,1999)
      write(*,'(i6,a)') ncolloc,
     &  ' collocated 25 and 50 km QuikSCAT wind pairs compared'
      write(*,'(6x,a,f12.8,a)')          
     &  ' average wind speed difference : ', sum_del_spd/max(1,ncolloc),
     &  ' m/s'
      write(*,'(6x,a,f12.8,a)')          
     &  ' average wind direc difference : ', sum_del_dir/max(1,ncolloc),
     &  ' degrees'

      write(*,'(6x,f5.2,a,i6,a,i6,a)')
     &  100.*real(noceanr50)/real(max(1,noceanr50+nocean50)),
     &  '% of 50 km OCEAN reports contaminated by heavy rain (',
     &  noceanr50, '/', noceanr50+nocean50, ')'

      write(*,*)
      write(*,*)'Number of 50km WVCs with wind product:',noskip
      write(*,*)'For these, the QC statistics is:'
      do i=1,2
         if(sum(nr(:,i)).ne.noskip) write(*,*)'WARNING: ',
     &   'inconsistency in rain flag statistics!!'
      enddo

      write(*,*)
      write(*,*)'Used rainflag: ',IRAIN_FLAG,TRIM(CRAINFLAG)
      write(*,*)'Delivered wind product:',trim(windproduct)
      write(*,'(A2,2A29)')' ','Rain flag','dist2cone 1st wind'
      do n=0,4
        if(noskip+skip.eq.0) cycle 
        write(*,'( I2,2(A,I6,A,I6,A,F6.2,A) )')n,
     &  ('    (',nr(n,i),'/',sum(nr(:,i)),') =',
     &  (100.*nr(n,i))/max(1,sum(nr(:,i))),' %',i=1,2)
      enddo

 1999 format(/'++ QSCAT WIND RETRIEVAL PROCESSING SUMMARY ++++')

!     -----------------------------------------------------------------
!*    6.  Clean up/Close files

!     -----------------------------------------------------------------
!*    7.  Fini

!     y=etime(tm)

!     WRITE(*,'(/a,f8.2,a)') 
!    & 'Elapsed time for 25 to 50km conversion : ', y/60., ' min'

     
      end

      subroutine write_50kmbufr
     i     ( outfile, skip_wvc,
     i     Rev_Number, Satellite_ID, Instrument_ID, GMF_ID, Software_ID,
     i     Ibufr_Subtype,
     i     WVC_Row_Time_50km, WVC_Row_50km, WVC_Lat_50km, WVC_Lon_50km,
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
     &     MP_Rain_50km,NOF_Rain_50km,MP_bias_50km,Rn_50km,
     o     nmessout, nsubout )


!
!
!     PURPOSE:
!
!        Write one 50 km QSCAT BUFR message.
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
!          call pbopen                  |  from ECMWF BUFR software
!          call d2md                    |  from AER
!          call bufren                  |  from ECMWF BUFR software
!          call pbwrite                 |  from ECMWF BUFR software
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
!
!
!     -----------------------------------------------------------------

      USE QINVERT, ONLY : s0_usable

!     50 km QSCAT data
!     NumberWindVectorCells, NumberBeams, MaximumWinds, MaxiumumSigma0s
      integer, parameter :: nwvc50=38
      integer, parameter :: nb=4
      integer, parameter :: mwind=4
      integer, parameter :: ms0=4

!     NumberParameters_Identification, NumberParameters_WIND, NumberParameters_Sigma0
      integer, parameter :: npid=24
      integer, parameter :: npwind=5
      integer, parameter :: nps0=14

!     NumberParameters
      integer, parameter :: np=npid+npwind*mwind+nb*(1+nps0*ms0)

!     Interface arguments.

      character*256, intent(in) :: outfile
      logical, dimension(nwvc50), intent(in) :: skip_wvc

!  QSCAT 50 km Data Storage Arrays

      integer, intent(in) :: Rev_Number, Satellite_ID, Instrument_ID, 
     & GMF_ID, Software_ID, Ibufr_Subtype

      character*24, intent(in) :: WVC_Row_Time_50km

      real, dimension(nwvc50), intent(in) ::
     &              WVC_Lat_50km, WVC_Lon_50km,
     &              Model_Speed_50km, Model_Dir_50km

      real, dimension(ms0,nb,nwvc50), intent(in) ::
     &              Sigma0_Lat_50km, Sigma0_Lon_50km,
     &              Sigma0_Azimuth_50km, Sigma0_Incidence_50km,
     &              Sigma0_50km, Kp_Alpha_50km, Kp_Beta_50km,
     &              Kp_Gamma_50km, Sigma0_Atten_50km

      real, dimension(mwind,nwvc50), intent(in) ::
     &              Wind_Speed_50km, Wind_Dir_50km,
     &              Wind_Speed_Err_50km,  Wind_Dir_Err_50km,
     &              Max_Likelihood_Est_50km

      integer, intent(in) :: WVC_Row_50km

!     unchanged from 25 to 50: Rev_Number, Satellite_ID,
!                              Instrument_ID, GMF_ID, Software_ID

      integer, dimension(nwvc50), intent(in) ::
     &              WVC_Quality_Flag_50km, Num_Ambigs_50km,
     &              WVC_Selection_50km, Sigma0_In_Cell_50km,
     &              WVC_Col_50km, Num_Fore_Inner_50km,
     &              Num_Fore_Outer_50km, Num_Aft_Inner_50km,
     &              Num_Aft_Outer_50km

      integer, dimension(ms0,nb,nwvc50), intent(in) ::
     &              Sigma0_Surface_50km,
     &              Sigma0_Qual_Flag_50km,
     &              Sigma0_Mode_Flag_50km,
     &              K_Polar_50km

      real   , dimension(ms0,nwvc50), intent(in) ::  MP_Rain_50km
      integer, dimension(ms0,nwvc50), intent(in) :: NOF_Rain_50km
      real   , dimension(nwvc50)    , intent(in) ::  MP_Bias_50km
      real   , dimension(ms0,nwvc50), intent(in) ::  Rn_50km

      real, intent(in) ::  Sat_Motion_50km
      integer, intent(inout) :: nmessout, nsubout

c     BUFR parameters
c     Maximum length of each BUFR section
      integer jsec0, jsec1, jsec2, jsec3, jsec4, jbufl
      parameter(jsec0=3, jsec1=40, jsec2=4096, jsec3=4, jsec4=2, jbufl=
     & 8192)
c     Maximum length of delayed replication factors
      integer kdlen
      parameter (kdlen=200)

c     BUFR variables and workspace
      integer ktdlen, kbufl, ksize
      integer kbufr(jbufl)
      integer ksec0(jsec0), ksec1(jsec1),
     $        ksec2(jsec2), ksec3(jsec3), ksec4(jsec4)
      integer kdata(kdlen)
      integer ktdlst(500)  ! can hold up to 500 data descriptors
      real, dimension(np,nwvc50) :: values
      real, parameter :: rmiss = 1.7E38
      real, parameter :: MISSING = -777.77
      character*80 cvals(np)

c     Unit numbers for output file
      integer unitB
      save unitB
      integer return_code


c     Date/Time conversion variables
      integer year, month, day, hour, minute, second, days

!     first           - switch used to open output file upon the first call
      logical :: first
      save :: first
      data first /.true./

!     -----------------------------------------------------------------
!*    1.  Open output file

      if (first) then
         return_code=0
         call pbopen(unitB,outfile(1:index(outfile,' ')-1),
     &        'w',return_code)
         if (return_code.eq.-1) stop 'Open failed'
         if (return_code.eq.-2) stop 'Invalid input file name'
         if (return_code.eq.-3) stop 'Invalid open mode specified'
         first = .false.
      endif

!     -----------------------------------------------------------------
!*    2. Change WVC_Row_Time to year, month, day, hour, min ,sec

      read(WVC_Row_Time_50km,99) year, days, hour, minute, second
      call d2md(year,days,month,day)

 99   format(i4,1x,i3,1x,i2,1x,i2,1x,i2,1x,i2)

!     -----------------------------------------------------------------
!*    3.  Store data in values array

!     3.1 Initialize values array

      do iwvc=1,nwvc50
         do ip=1,np
            values(ip,iwvc)=rmiss
         end do
      end do

      nsub=0
      do 90 iwvc=1,nwvc50

         if (skip_wvc(iwvc)) goto 90
!      write(*,*) 'in write : WVC_Lat_50km WVC_Lon_50km =',WVC_Lat_50km(iwvc),WVC_Lon_50km(iwvc)

         nsub=nsub+1

c     Set satellite id to 281 for QuikSCAT satellite
         values(1,nsub)=float(Satellite_ID)

c     Set direction of motion
         values(2,nsub)=Sat_Motion_50km

c     Set Instrument ID to QSCAT
         values(3,nsub)=float(Instrument_ID)

c     Wind Scatterometer Geophysical Model Function
         values(4,nsub)=float(GMF_ID)

c     JPL Software Build Identifier
         values(5,nsub)=float(Software_ID)

c     Along Track Resolution (m)
         values(6,nsub)=Along_Track_Res_50km

c     Cross Track Resolution (m)
         values(7,nsub)=Cross_Track_Res_50km

c     Orbit number
         if (Rev_Number == int(MISSING)) then
            values(8,nsub)=rmiss
         else
            values(8,nsub)=float(Rev_Number)
         end if

c     year,month,day,hour,minute,second (TBD: use WVC_Row_Time_50km)
         values(9,nsub)=float(year)
         values(10,nsub)=float(month)
         values(11,nsub)=float(day)
         values(12,nsub)=float(hour)
         values(13,nsub)=float(minute)
         values(14,nsub)=float(second)

c     Store Lat/Lon if Wind Retrieval was performed

         if (Num_Ambigs_50km(iwvc) .gt. 0) then

c     Geodetic latitude of WVC
            values(15,nsub)=WVC_Lat_50km(iwvc)

c     East/West longitude of WVC
            values(16,nsub)=WVC_Lon_50km(iwvc)

         endif

c     Along track row number.
         values(17,nsub)=float(WVC_Row_50km)

c     Cross track cell number WVC_Col.
         values(18,nsub)=float(iwvc)

c     WVC quality flag WVC_Quality_Flag
         if(WVC_Quality_Flag_50km(iwvc) >= 0) then
           values(19,nsub)=
     +     float(WVC_Quality_Flag_50km(iwvc))
         endif

         if (Num_Ambigs_50km(iwvc) .gt. 0) then

c     NCEP Model Wind Direction and Speed
            values(20,nsub)=Model_Dir_50km(iwvc)
            values(21,nsub)=Model_Speed_50km(iwvc)

         endif

c     Number of vector ambiguities Num_Ambigs
         values(22,nsub)=float(Num_Ambigs_50km(iwvc))

c     Index of selected wind vector WVC_Selection
c     For QuikSCAT 50 km winds, no ambiguity removal is
c     so set element 23 to missing data indicator.
         values(23,nsub)=rmiss

c     Total number of Sigma0 measurements Sigma0_In_Cell
         values(24,nsub)=Sigma0_In_Cell_50km(iwvc)

c     Winds
         do iwind=1,Num_ambigs_50km(iwvc)
            iptr=npid + (iwind-1)*npwind

c     Wind speed
            values(1+iptr,nsub)=Wind_Speed_50km(iwind,iwvc)

c     Formal uncertainty in speed Wind_Speed_Err
            values(2+iptr,nsub)=Wind_Speed_Err_50km(iwind,iwvc)

c     Wind direction
            values(3+iptr,nsub)=Wind_Dir_50km(iwind,iwvc)

c     Formal uncertainty in direction Wind_Dir_Err
            values(4+iptr,nsub)=Wind_Dir_Err_50km(iwind,iwvc)

c     Likelihood computed for solution Max_Likelihood_Est
            values(5+iptr,nsub)=-1.*Max_Likelihood_Est_50km(iwind,iwvc)
         end do

c     For each beam
         do ib=1,nb

c     For each Sigma0 measurement
            if (ib .eq. 1) then
               Num_Beam = Num_Fore_Inner_50km(iwvc)
            elseif (ib .eq. 2) then
               Num_Beam = Num_Fore_Outer_50km(iwvc)
            elseif (ib .eq. 3) then
               Num_Beam = Num_Aft_Inner_50km(iwvc)
            elseif (ib .eq. 4) then
               Num_Beam = Num_Aft_Outer_50km(iwvc)
            endif

            iptr1=npid + mwind*npwind + (ib-1)*(1 + nps0*ms0)

c     Number of values for this flavor
            values(iptr1+1,nsub)=float(Num_Beam)

c     Check values of rainflags and store them
c
            do im = 1, ms0

               iptr=iptr1 + 1 + (im-1)*nps0 

               if(ib.eq.1) then
                 if(MP_Rain_50km(im,iwvc).lt.0.0  .or.
     &              MP_Rain_50km(im,iwvc).gt.1.0) then
                    values(14+iptr,nsub)=rmiss
                 else
                    values(14+iptr,nsub)=100.*MP_Rain_50km(im,iwvc)
                 endif
               else if (ib.eq.2) then
                 if(NOF_Rain_50km(im,iwvc).lt.0    .or.
     &              NOF_Rain_50km(im,iwvc).gt.250) then
                    values(14+iptr,nsub)=rmiss
                 else
                    values(14+iptr,nsub)=NOF_Rain_50km(im,iwvc)
                 endif
               else if (ib.eq.3) then
                    values(14+iptr,nsub)=MP_bias_50km(iwvc)
                    if(im.eq.4)values(14+iptr,nsub)=
     &                         float(WVC_Quality_Flag_50km(iwvc))
               else if (ib.eq.4) then
                 if(Rn_50km(im,iwvc).ge.0. .and. 
     &              Rn_50km(im,iwvc).le.250.) then
                    values(14+iptr,nsub)=Rn_50km(im,iwvc)
                 else
                    values(14+iptr,nsub)=NOF_Rain_50km(im,iwvc)
                 endif
               else
                    values(14+iptr,nsub)=rmiss
               endif

c              store only sigma's with valid kp's.
c              sigma's without kp's have not been used in
c              invert50
c              Note that Num_Beam may be larger than the number
c              of sigma's stored. Num_beam therefore merely
c              represents the original number of sigma's
c
               if(s0_usable(im,ib,iwvc).eq.1) cycle

               values(1+iptr,nsub)=Sigma0_Lat_50km(im,ib,iwvc)
               values(2+iptr,nsub)=Sigma0_Lon_50km(im,ib,iwvc)
               values(3+iptr,nsub)=Sigma0_Atten_50km(im,ib,iwvc)
               values(4+iptr,nsub)=Sigma0_Azimuth_50km(im,ib,iwvc)
               values(5+iptr,nsub)=Sigma0_Incidence_50km(im,ib,iwvc)
               values(6+iptr,nsub)=K_Polar_50km(im,ib,iwvc)
               values(7+iptr,nsub)=Sigma0_50km(im,ib,iwvc)
               values(8+iptr,nsub)=Kp_Alpha_50km(im,ib,iwvc)
               values(9+iptr,nsub)=Kp_Beta_50km(im,ib,iwvc)
               values(10+iptr,nsub)=Kp_Gamma_50km(im,ib,iwvc)
               values(11+iptr,nsub)=Sigma0_Qual_Flag_50km(im,ib,iwvc)
               values(12+iptr,nsub)=Sigma0_Mode_Flag_50km(im,ib,iwvc)
               values(13+iptr,nsub)=Sigma0_Surface_50km(im,ib,iwvc)
            end do
         end do
 90   end do

      if(nsub==0) return

c**   2. Set BUFR message data descriptor list
c        -------------------------------------

      ktdlst(1) = 312211
      ktdlen = 1

c*    3.5 Create BUFR sections 0-3
c         ------------------------

c     set section 0

      ksec0(1)=0
      ksec0(2)=0
      ksec0(3)=3                ! BUFR edition number

c     set section 1

      ksec1( 1)=18
      ksec1( 2)=3
      ksec1( 3)=98              ! Originating centre (98 = ECMWF)
                                ! (98 = ECMWF; 85 = Toulouse but links to create)
      ksec1( 4)=0               ! Originating sub-centre (none)
      ksec1( 5)=0               ! Update sequence number (none)
      ksec1( 6)=12              ! Bufr message type (12 = Surface data (satellite))
      ksec1( 7)=Ibufr_Subtype   ! Bufr message subtype (137/135 = local ECMWF value for QuikSCAT/Oceansat-2 data)
      ksec1( 8)=1               ! Version number of local table
      ksec1( 9)=mod(year-1,100)+1 ! |
      ksec1(10)=month           ! |
      ksec1(11)=day             ! |date/time of this WVC row
      ksec1(12)=hour            ! |
      ksec1(13)=minute          ! |
      ksec1(14)=0
      ksec1(15)=6               ! Version number of master table
      ksec1(16)=0
      ksec1(17)=0
      ksec1(18)=0

c     set section 3

      ksec3(3)=nsub             ! number of subsets in this message
      ksec3(4)=192              ! data compression (192 = on, 128 = off)

c*    3.6 set AER undefined values to BUFR undefined values

      do iwvc=1,nwvc50
       do ip=1,np
        if(values(ip,iwvc).eq.MISSING) then
         write(*,*)'WARNING: output BUFR contains AER missing values'
         values(ip,iwvc)=rmiss
        endif
       end do
      end do


c*    3.7 Encode bufr message
c         -------------------

      return_code=0

      call bufren( ksec0,ksec1,ksec2,ksec3,ksec4,
     1             ktdlen,ktdlst,kdlen,kdata,np,
     2             np*nsub,values,cvals,kbufl,kbufr,return_code)

      if(return_code.gt.0) then
         write(*,*) 'return_code=', return_code
         stop 'Call to bufren failed.'
      endif


c*    3.8 Write bufr message to output file
c         ---------------------------------

      ksize=kbufl*4
      call pbwrite(unitB,kbufr,ksize,return_code)
      if(return_code.lt.0) then
         write(*,*) 'return_code=', return_code
         stop 'Call to pbwrite failed.'
      endif

      nmessout=nmessout+1
      nsubout=nsubout+nsub

      end

!     subroutine map_bufr_seq_312211_to_mgdr(values,np,nsubsets,
      subroutine oulan_map_bufr_quikscat(values,np,nsubsets,
     o     WVC_Row_Time,                
     o     Rev_Number,                  
     o     WVC_Row,                     
     o     WVC_Lat,                     
     o     WVC_Lon,                     
     o     WVC_Quality_Flag,            
     o     Model_Speed,                 
     o     Model_Dir,                   
     o     Num_Ambigs,                  
     o     Wind_Speed,                  
     o     Wind_Dir,                    
     o     Wind_Speed_Err,              
     o     Wind_Dir_Err,                
     o     Max_Likelihood_Est,          
     o     WVC_Selection,               
     o     Sigma0_In_Cell,              
     o     Sigma0_Lat,                  
     o     Sigma0_Lon,                  
     o     Sigma0_Azimuth,              
     o     Sigma0_Incidence,            
     o     Sigma0,                      
     o     Kp_Alpha,                    
     o     Kp_Beta,                     
     o     Kp_Gamma,                    
     o     Sigma0_Atten_Value,          
     o     Sigma0_Qual_Flag,            
     o     Sigma0_Mode_Flag,            
     o     Sigma0_Surface_Flag,
     o     MP_Rain_Index,
     o     NOF_Rain_Index,
     o     MP_Bias,
     o     Rn,
     o     Satellite_ID,
     o     Sat_Motion,
     o     Instrument_ID,
     o     Cross_Track_Res,
     o     Along_Track_Res,
     o     WVC_Col,                              
     o     GMF_ID,
     o     Software_ID,
     o     Num_Fore_Inner,                       
     o     Num_Fore_Outer,                       
     o     Num_Aft_Inner,                        
     o     Num_Aft_Outer,
     o     K_Polar)
!    o     Sigma0_Variance_QC)


C
C**** *map_bufr_seq_312211_to_mgdr*
C
C
C     PURPOSE.
C     --------
C
C          Maps values from a decoded QSCAT BUFR 50km
C          to storage arrays by data type.
C
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *MAP_BUFR2MGDR* (VALUES,
C     o                    DATE_TIME,
C     o                    REV,
C     o                    ROW,
C     o                    WVC_LAT,
C     o                    .
C     o                    .
C     o                    .
C     o                    SURFACE_FLAG )
C
C          INPUT :
C               *VALUES*   - real array (expanded data values)
C
C          OUTPUT :
C               *WVC_Row_Time*  - Mean time for measurements in this WVC row
C               *Rev_Number*    - Orbit number
C               *WVC_Row*       - Along-track row number
C                .
C                .           - remaining storage arrays for QSCAT row data
C                .
C
C     METHOD.
C     -------
C
C         1. First, store values in a local array.
C         2. Fill QSCAT MGDR arrays with data values.
C
C
C     EXTERNALS.
C     ----------
C
C          CALL OULAN_MOISJOUR_TO_QUANTIEME
C
C     REFERENCE.
C     ----------
C
C          map_bufr_seq_312028_to_mgdr.F
C          write_50kmbufr.F      
C          M. Leidner    *AER*             1999
C          ARPEGE/IFS code.
C
C     AUTHOR.
C     -------
C
C          C. PAYAN      *Meteo France*    janvier 2004      
C
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
C
C     ------------------------------------------------------------------

      implicit none

c     Parameters for dimensioning storage arrays for scatterometer data
!     50 km QSCAT data
!     NumberWindVectorCells, NumberBeams, MaximumWinds, MaxiumumSigma0s
      integer, parameter :: nwvc=38
      integer, parameter :: nb=4
      integer, parameter :: mwind=4
      integer, parameter :: ms0=4

!     NumberParameters_Identification, NumberParameters_WIND, NumberParameters_Sigma0
      integer, parameter :: npid=24
      integer, parameter :: npwind=5
      integer, parameter :: nps0=14

      integer, parameter :: npdat=npid+npwind*mwind+nb*(1+nps0*ms0)

c     Input/Output interface variables
      integer np, nsubsets
      real  values(np,nsubsets)
      character*24  WVC_Row_Time
      real
     $              WVC_Lat(nwvc),
     $              WVC_Lon(nwvc),
     $              Model_Speed(nwvc),
     $              Model_Dir(nwvc),
     $              Wind_Speed(mwind,nwvc),
     $              Wind_Dir(mwind,nwvc),
     $              Wind_Speed_Err(mwind,nwvc),
     $              Wind_Dir_Err(mwind,nwvc),
     $              Max_Likelihood_Est(mwind,nwvc),
     $              Sigma0_Lat(ms0,nb,nwvc),
     $              Sigma0_Lon(ms0,nb,nwvc),
     $              Sigma0_Azimuth(ms0,nb,nwvc),
     $              Sigma0_Incidence(ms0,nb,nwvc),
     $              Sigma0(ms0,nb,nwvc),
     $              Kp_Alpha(ms0,nb,nwvc),
     $              Kp_Beta(ms0,nb,nwvc),
     $              Kp_Gamma(ms0,nb,nwvc),
     $              Sigma0_Atten_Value(ms0,nb,nwvc),
     $              MP_Rain_Index(ms0,nwvc),
     $              Rn(ms0,nwvc),
     $              MP_bias(nwvc)
      integer
     $              Rev_Number,     
     $              WVC_Row,
     $              WVC_Quality_Flag(nwvc),
     $              Num_Ambigs(nwvc),
     $              WVC_Selection(nwvc),
     $              Sigma0_In_Cell(nwvc),
     $              Sigma0_Surface_Flag(ms0,nb,nwvc),
     $              Sigma0_Qual_Flag(ms0,nb,nwvc),
     $              Sigma0_Mode_Flag(ms0,nb,nwvc),
     $              K_Polar(ms0,nb,nwvc),
     $              NOF_Rain_Index(ms0,nwvc)

      integer Software_ID
      integer
     $              Satellite_ID,
     $              Instrument_ID,
     $              GMF_ID,
     $              WVC_Col(nwvc),
     $              Num_Fore_Inner(nwvc),
     $              Num_Fore_Outer(nwvc),
     $              Num_Aft_Inner(nwvc),
     $              Num_Aft_Outer(nwvc)
      real
     $              Cross_Track_Res, Along_Track_Res, Sat_Motion

c     Local variables for filling the values array
      integer iwvc, iwind, iptr, iptrb, iptrs, imb, ims, icel, jwvc
      integer i, j, kyear, kmonth, khour, kday, kdays, kminute, ksecond
      real    MISSING, RMISS, EPS

c     Local work space
      real    work(np,nwvc)

      data MISSING /-777.77/, RMISS /1.7E38/, EPS /10.E-10/

C     ------------------------------------------------------------------

c*    1. First, store values in a local array.
c        -------------------------------------

      if (npdat.gt.np) then
        write(*,*)'np should be larger than npdat',
     &            ' (np,npdat) = ', np,npdat
        call abort
      endif

      do j=1,nsubsets          ! loop over subsets
         do i=1,npdat          ! loop over elements
            work(i,j) = values(i,j)
            if (abs(work(i,j)-RMISS).lt.EPS) work(i,j) = MISSING
         enddo
      enddo


c*    2. Fill QSCAT MGDR arrays with data values.
c        -----------------------------------------

c     Reconstruct the QSCAT Time Tag from BUFR elements

      kyear     = int(work( 9,1))
      if(kyear.eq.100) kyear=0   ! handle century events in BUFR
      kmonth    = int(work(10,1))
      kday      = int(work(11,1))
      khour     = int(work(12,1))
      kminute   = int(work(13,1))
      ksecond   = int(work(14,1))

      kdays = 0
      CALL OULAN_MOISJOUR_TO_QUANTIEME (kyear,kmonth,kday,kdays) 
      
      write(WVC_Row_Time,100) kyear, kdays, khour, kminute, ksecond, 0
  100 format(i4.4,'-',i3.3,'T',i2.2,':',i2.2,':',i2.2,'.',i3.3)

      Satellite_ID                           = int(work(1,1))
      Sat_Motion                             = work(2,1)
      Instrument_ID                          = int(work(3,1))
      GMF_ID                                 = int(work(4,1))
      Software_ID                            = int(work(5,1))
      Cross_Track_Res                        = int(work(7,1))
      Along_Track_Res                        = int(work(6,1))
      Rev_Number                             = int(work(8,1))
      WVC_Row                                = int(work(17,1))

      icel = 1
      do 200 iwvc=1,nwvc

         WVC_Col(iwvc)                       = int(MISSING)
         WVC_Quality_Flag(iwvc)              = int(MISSING)
         WVC_Lat(iwvc)                       = MISSING
         WVC_Lon(iwvc)                       = MISSING
         Model_Dir(iwvc)                     = MISSING
         Model_Speed(iwvc)                   = MISSING
         Num_Ambigs(iwvc)                    = int(MISSING)
         WVC_Selection(iwvc)                 = int(MISSING)
         Sigma0_In_Cell(iwvc)                = int(MISSING)
         MP_Bias(iwvc)                       = MISSING

         do ims=1,ms0
            MP_Rain_Index(ims,iwvc)          = MISSING
            NOF_Rain_index(ims,iwvc)         = int(MISSING)
            Rn(ims,iwvc)                     = MISSING
         enddo

         do iwind=1,mwind                      
            Wind_Speed(iwind,iwvc)           = MISSING
            Wind_Speed_Err(iwind,iwvc)       = MISSING
            Wind_Dir(iwind,iwvc)             = MISSING
            Wind_Dir_Err(iwind,iwvc)         = MISSING
            Max_Likelihood_Est(iwind,iwvc)   = MISSING
         enddo

c        For each Sigma0 measurement slot
         do imb = 1, nb

            if (imb .eq. 1) then
               Num_Fore_Inner(iwvc)          = int(MISSING)
            else if (imb .eq. 2) then           
               Num_Fore_Outer(iwvc)          = int(MISSING)
            else if (imb .eq. 3) then           
               Num_Aft_Inner(iwvc)           = int(MISSING)
            else if (imb .eq. 4) then           
               Num_Aft_Outer(iwvc)           = int(MISSING)
            endif

            do ims=1,ms0
               Sigma0_Lat(ims,imb,iwvc)              = MISSING
               Sigma0_Lon(ims,imb,iwvc)              = MISSING
               Sigma0_Atten_Value(ims,imb,iwvc)      = MISSING
               Sigma0_Azimuth(ims,imb,iwvc)          = MISSING
               Sigma0_Incidence(ims,imb,iwvc)        = MISSING
               K_Polar(ims,imb,iwvc)                 = int(MISSING)
               Sigma0(ims,imb,iwvc)                  = MISSING
               Kp_Alpha(ims,imb,iwvc)                = MISSING
               Kp_Beta(ims,imb,iwvc)                 = MISSING
               Kp_Gamma(ims,imb,iwvc)                = MISSING
               Sigma0_Qual_Flag(ims,imb,iwvc)        = int(MISSING)
               Sigma0_Mode_Flag(ims,imb,iwvc)        = int(MISSING)
               Sigma0_Surface_Flag(ims,imb,iwvc)     = int(MISSING)
!            Sigma0_Variance_QC(ims,imb,iwvc)      = MISSING
            enddo
            
         enddo

         if(icel .gt. nsubsets) goto 200

         jwvc = int(work(18,icel))

         if (iwvc .eq. jwvc) then

         WVC_Col(iwvc)                       = jwvc
!*     WVC_Quality_Flag eventually modified in Dist2cone Qc
         WVC_Quality_Flag(iwvc)              = int(work(19,icel))
         WVC_Lat(iwvc)                       = work(15,icel)
         WVC_Lon(iwvc)                       = work(16,icel)
         Model_Dir(iwvc)                     = work(20,icel)
         Model_Speed(iwvc)                   = work(21,icel)
         Num_Ambigs(iwvc)                    = int(work(22,icel))
         WVC_Selection(iwvc)                 = int(work(23,icel))
         Sigma0_In_Cell(iwvc)                = int(work(24,icel))

         do iwind=1,mwind
            iptr=npid + (iwind-1)*npwind
            Wind_Speed(iwind,iwvc)           = work(1+iptr,icel)
            Wind_Speed_Err(iwind,iwvc)       = work(2+iptr,icel)
            Wind_Dir(iwind,iwvc)             = work(3+iptr,icel)
            Wind_Dir_Err(iwind,iwvc)         = work(4+iptr,icel)
            Max_Likelihood_Est(iwind,iwvc)   = work(5+iptr,icel)
         enddo
         
c        For each beam
         do imb = 1, nb

c        For each Sigma0 measurement
            iptrb=npid + mwind*npwind + (imb-1)*(1 + nps0*ms0) + 1

            if (imb .eq. 1) then
               Num_Fore_Inner(iwvc)          = int(work(iptrb,icel))
            else if (imb .eq. 2) then
               Num_Fore_Outer(iwvc)          = int(work(iptrb,icel))
            else if (imb .eq. 3) then
               Num_Aft_Inner(iwvc)           = int(work(iptrb,icel))
            else if (imb .eq. 4) then
               Num_Aft_Outer(iwvc)           = int(work(iptrb,icel))
            endif

c        Values of rainflags
         
            do ims = 1, ms0
         
               iptrs = iptrb + (ims-1) * nps0
            
               if (imb .eq. 1) then
                  Mp_Rain_Index(ims,iwvc)    = work(14+iptrs,icel)
               else if (imb .eq. 2) then   
                  NOF_Rain_Index(ims,iwvc)   = int(work(14+iptrs,icel))
               else if (imb .eq. 3 .AND. ims .ne. 4) then
                     MP_Bias(iwvc)           = work(14+iptrs,icel)
!*           WVC_Quality_Flag not modified in follow. Not useful.
!               else if (imb .eq. 3) then
!                  if (ims .eq. 4) then
!                     WVC_Quality_Flag(iwvc)  = int(work(14+iptrs,icel))
!                  else
!                     MP_Bias(iwvc)              = work(14+iptrs,icel)
!                  endif
               else if (imb .eq. 4) then
                  Rn(ims,iwvc)               = work(14+iptrs,icel)
               endif
            
               Sigma0_Lat(ims,imb,iwvc)           = work(1+iptrs,icel)
               Sigma0_Lon(ims,imb,iwvc)           = work(2+iptrs,icel)
               Sigma0_Atten_Value(ims,imb,iwvc)   = work(3+iptrs,icel)
               Sigma0_Azimuth(ims,imb,iwvc)       = work(4+iptrs,icel)
               Sigma0_Incidence(ims,imb,iwvc)     = work(5+iptrs,icel)
               K_Polar(ims,imb,iwvc)              = work(6+iptrs,icel)
               Sigma0(ims,imb,iwvc)               = work(7+iptrs,icel)
               Kp_Alpha(ims,imb,iwvc)             = work(8+iptrs,icel)
               Kp_Beta(ims,imb,iwvc)              = work(9+iptrs,icel)
               Kp_Gamma(ims,imb,iwvc)             = work(10+iptrs,icel)
               Sigma0_Qual_Flag(ims,imb,iwvc)     = work(11+iptrs,icel)
               Sigma0_Mode_Flag(ims,imb,iwvc)     = work(12+iptrs,icel)
               Sigma0_Surface_Flag(ims,imb,iwvc)  = work(13+iptrs,icel)

            enddo   
         enddo
         icel = icel + 1

         endif
 200  continue

      return
      end

      subroutine map_bufr_seq_312026_to_mgdr (values,np,nsubsets,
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
!    o     Sigma0_Variance_QC )                       
C
C**** *MAP_BUFR2MGDR*
C
C     PURPOSE.
C     --------
C
C          Maps values from a decoded QSCAT BUFR message (i.e., one 25 km
C          WVC row) to storage arrays by data type.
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
C     First, the input values array is transferred to a local work array
C     with missing values set to a printable MDI.  Then, all data in the
C     work array is copied to storage arrays by data type (i.e., WVC
C     latitudes, sigma0, wind speeds, etc.).  The ordering of sigma0's
C     in the MGDR file are not reproduced, so the order of the sigma0
C     data elements for a given WVC will be different from the original
C     MGDR data.  Filled storage arrays are passed back to the calling
C     routine.
C
C         1. First, store values in a local array.
C         2. Fill QSCAT MGDR arrays with data values.
C
C
C     EXTERNALS.
C     ----------
C
C          CALL MD2D
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. LEIDNER    *AER*       22/02/99.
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
c     MaximumWINDs, NumberBeams, NumberWindVectorCells
      integer mwind, nb, nwvc
      parameter (mwind=4, nb=4, nwvc=76)

c     Parameters for filling the MGDR storage arrays
c     NumberParameters_IDentification
      integer npid
      parameter (npid=24)
c     NumberParameters_WIND, NumberParameters_Sigma0
      integer npwind, nps0, npdat
      parameter (npwind=5, nps0=14)
      parameter (npdat = npid+mwind*npwind+nb*(1+nps0)) ! used number

c     Input/Output interface variables
      integer np
      integer nsubsets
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
     $              Sigma0_Lat(nb,nwvc),
     $              Sigma0_Lon(nb,nwvc),
     $              Sigma0_Azimuth(nb,nwvc),
     $              Sigma0_Incidence(nb,nwvc),
     $              Sigma0(nb,nwvc),
     $              Kp_Alpha(nb,nwvc),
     $              Kp_Beta(nb,nwvc),
     $              Kp_Gamma(nb,nwvc),
     $              Sigma0_Atten_Value(nb,nwvc)
      integer
     $              Rev_Number,     
     $              WVC_Row,
     $              WVC_Quality_Flag(nwvc),
     $              Num_Ambigs(nwvc),
     $              WVC_Selection(nwvc),
     $              Sigma0_In_Cell(nwvc),
     $              Sigma0_Surface_Flag(nb,nwvc),
     $              Sigma0_Qual_Flag(nb,nwvc),
     $              Sigma0_Mode_Flag(nb,nwvc)

      integer Software_ID
      integer
     $              Satellite_ID, Instrument_ID, GMF_ID,
     $              WVC_Col(nwvc),
     $              Num_Fore_Inner(nwvc),
     $              Num_Fore_Outer(nwvc),
     $              Num_Aft_Inner(nwvc),
     $              Num_Aft_Outer(nwvc),
     $              K_Polar(nb,nwvc)
      real
     $              Cross_Track_Res, Along_Track_Res, Sat_motion
!    $              Sigma0_Variance_QC(nb,nwvc),

c     Local variables for filling the values array
      integer iwvc, iwind, iptr, im, icel
      integer i, j, kyear, kmonth, khour, kday, kdays, kminute, ksecond
      real    MISSING, RMISS, EPS

c     Local work space
      real, allocatable :: work(:,:)

      data MISSING /-777.77/, RMISS /1.7E38/, EPS /10.E-10/

C     ------------------------------------------------------------------


!      write(*,*) 'top o map_bufr2mgdr'
c*    1. First, store values in a local array.
c        -------------------------------------

      allocate(work(np,nsubsets))

!      WRITE(*,*) 'top of map_, nsubsets=',nsubsets
      if (npdat.gt.np) then
        write(*,*)'np should be larger than npdat',
     &            ' (np,npdat) = ', np,npdat
        call abort
      endif

      do j=1,nsubsets ! loop over subsets
         do i=1,npdat ! loop over elements
            work(i,j) = values(i,j)

            if (abs(work(i,j)-RMISS).lt.EPS) work(i,j) = MISSING

         enddo
!        Store WVC cell numbers
         WVC_Col(j) = int(work(18,j)) 
      enddo


c*    2. Fill QSCAT MGDR arrays with data values.
c        -----------------------------------------

c     Reconstruct the QSCAT Time Tag from BUFR elements

      kyear     = int(work(9,1))
      kmonth    = int(work(10,1))
      kday      = int(work(11,1))
      khour     = int(work(12,1))
      kminute   = int(work(13,1))
      ksecond   = int(work(14,1))

      kdays = 0
      call md2d (kyear,kmonth,kday,kdays) 
      
      write(WVC_Row_Time,100) kyear, kdays, khour, kminute, ksecond, 0
  100 format(i4.4,'-',i3.3,'T',i2.2,':',i2.2,':',i2.2,'.',i3.3)

      Satellite_ID                           = int(work(1,1))
      Sat_Motion                             = work(2,1)
      Instrument_ID                          = int(work(3,1))
      GMF_ID                                 = int(work(4,1))
      Software_ID                            = int(work(5,1))
      Cross_Track_Res                        = int(work(6,1))
      Along_Track_Res                        = int(work(7,1))
      Rev_Number                             = int(work(8,1))
      WVC_Row                                = int(work(17,1))

      icel = 1
      do iwvc=1,nwvc

!         WRITE(*,*) 'iwvc WVC_Col =', iwvc,WVC_Col(icel)

         if (iwvc /= WVC_Col(icel) .or. iwvc > nsubsets) cycle

!         WRITE(*,*) '        icel =', icel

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

c        For each Sigma0 measurement slot
         do im = 1, nb

            iptr=npid + mwind*npwind + (im-1)*(1 + nps0) + 1

            if (im .eq. 1) then
               Num_Fore_Inner(iwvc)          = work(iptr,icel)
            else if (im .eq. 2) then
               Num_Fore_Outer(iwvc)          = work(iptr,icel)
            else if (im .eq. 3) then
               Num_Aft_Inner(iwvc)           = work(iptr,icel)
            else if (im .eq. 4) then
               Num_Aft_Outer(iwvc)           = work(iptr,icel)
            endif

      if (iwvc==1 .or. iwvc==2) then
!        write(*,*) 'iwvc icel im Num_ =',iwvc,icel,im,work(iptr,icel)
      endif

            Sigma0_Lat(im,iwvc)              = work(1+iptr,icel)
            Sigma0_Lon(im,iwvc)              = work(2+iptr,icel)
            Sigma0_Atten_Value(im,iwvc)      = work(3+iptr,icel)
            Sigma0_Azimuth(im,iwvc)          = work(4+iptr,icel)
            Sigma0_Incidence(im,iwvc)        = work(5+iptr,icel)
            K_Polar(im,iwvc)                 = work(6+iptr,icel)
            Sigma0(im,iwvc)                  = work(7+iptr,icel)
            Kp_Alpha(im,iwvc)                = work(8+iptr,icel)
            Kp_Beta(im,iwvc)                 = work(9+iptr,icel)
            Kp_Gamma(im,iwvc)                = work(10+iptr,icel)
            Sigma0_Qual_Flag(im,iwvc)        = work(11+iptr,icel)
            Sigma0_Mode_Flag(im,iwvc)        = work(12+iptr,icel)
            Sigma0_Surface_Flag(im,iwvc)     = work(13+iptr,icel)
!           Sigma0_Variance_QC(im,iwvc)      = work(14+iptr,icel)
            
         enddo
         icel = icel + 1
      enddo

      deallocate (work)

      return
      end

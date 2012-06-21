!     subroutine read_qscat50kmbufr
      subroutine oulan_read_bufr_quikscat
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
     o     MP_bias, Rn,
     o        Satellite_ID, Instrument_ID,
     o        Cross_Track_Res, Along_Track_Res,
     o        WVC_Col, GMF_ID, Software_ID,
     o        Num_Fore_Inner, Num_Fore_Outer,
     o        Num_Aft_Inner, Num_Aft_Outer,
     o        K_Polar, 
     o        KBUFL, KBUFF, leof )

!
!
!     PURPOSE:
!
!        Read one 50 km QSCAT BUFR message and return MGDR storage
!        arrays filled with the data for one WVC row.
!
!
!     INTERFACE:
!
!
!
!     METHOD:
!
!     0.  Initialize constants and variables.
!     1.  Open file containing bufr data (first time only).
!     2.  Read BUFR message.
!     2.1  Check if we want to use this message
!     3.  Expand BUFR message.
!     3.1  Check if message is original or rainy.
!     4.  Store BUFR data values in QSCAT MGDR storage arrays.
!     4.1  Initialize Storage arrays
!     4.2  Store BUFR values array in MGDR Storage Arrays
!
!
!     EXTERNALS.
!
!          call pbopen                        |  from ECMWF BUFR software
!          call pbbufr                        |  from ECMWF BUFR software
!          call bus012                        |  from ECMWF BUFR software
!          call bufrex                        |  from ECMWF BUFR software
!          call OULAN_MAP_BUFR_QUIKSCAT       |  from Meteo France
!
!
!     LANGUAGE: f90
!
!
!     Reference.
!
!          read_qscat25kmbufr.F
!          write_50kmbufr.F
!          M. Leidner    *AER*       1999
!          ARPEGE/IFS Code
!
!     Author.
!
!          C. Payan *Meteo France*   janvier 2004
!
!     Modifications.
!
!     -----------------------------------------------------------------

      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      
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

!     NumberParameters
      integer, parameter :: np=npid+npwind*mwind+nb*(1+nps0*ms0)

!     Interface arguments.

      character *256, intent(in)  :: infile
      integer,        intent(in)  :: n
      integer,        intent(in)  :: nskip, nmess

!  QSCAT 50 km Data Storage Arrays

      integer, intent(out) :: Rev_Number, Satellite_ID, Instrument_ID, 
     & GMF_ID, Software_ID

      character*24, intent(out) :: WVC_Row_Time

      real, dimension(nwvc), intent(out) ::
     &              WVC_Lat, WVC_Lon,
     &              Model_Speed, Model_Dir

      real, dimension(ms0,nb,nwvc), intent(out) ::
     &              Sigma0_Lat, Sigma0_Lon,
     &              Sigma0_Azimuth, Sigma0_Incidence,
     &              Sigma0, Kp_Alpha, Kp_Beta,
     &              Kp_Gamma, Sigma0_Atten_Value

      real, dimension(mwind,nwvc), intent(out) ::
     &              Wind_Speed, Wind_Dir,
     &              Wind_Speed_Err,  Wind_Dir_Err,
     &              Max_Likelihood_Est

      integer, intent(out) :: WVC_Row

!     unchanged from 25 to 50: Rev_Number, Satellite_ID,
!                              Instrument_ID, GMF_ID, Software_ID

      integer, dimension(nwvc), intent(out) ::
     &              WVC_Quality_Flag, Num_Ambigs,
     &              WVC_Selection, Sigma0_In_Cell,
     &              WVC_Col, Num_Fore_Inner,
     &              Num_Fore_Outer, Num_Aft_Inner,
     &              Num_Aft_Outer

      integer, dimension(ms0,nb,nwvc), intent(out) ::
     &              Sigma0_Surface_Flag,
     &              Sigma0_Qual_Flag,
     &              Sigma0_Mode_Flag,
     &              K_Polar

      real   , dimension(ms0,nwvc), intent(out) ::  MP_Rain_Index
      integer, dimension(ms0,nwvc), intent(out) ::  NOF_Rain_Index
      real   , dimension(nwvc)    , intent(out) ::  MP_Bias
      real   , dimension(ms0,nwvc), intent(out) ::  Rn

      real   ::     Sat_Motion

!     BUFR parameters and arrays
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
     1          JSEC4=   2,JELEM=20000,JSUBS=400,JCVAL=150 ,JBUFL=8192,
     2          JBPW =  32,JTAB =1000,JCTAB=120,JCTST=1800,JCTEXT=1200,
     3          JKEY=46,JBYTE=80000)

      PARAMETER (KELEM=2000)
      PARAMETER (KVALS=20000)

      INTEGER KBUFF(JBUFL)
      INTEGER KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
      INTEGER KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER KEY  (JKEY)

      INTEGER KTDLST(JELEM),KTDEXP(JELEM)

      CHARACTER*64 CNAMES(KELEM)
      CHARACTER*24 CUNITS(KELEM)
      CHARACTER*80 CVALS(KVALS)

!     Preliminary data BUFR sequence discriptor
!      integer, parameter :: nprelim_seq_descr=312026
!     Rainy data BUFR sequence discriptor
!      integer, parameter :: nrainy_seq_descr=312028
!     Preliminary data BUFR sequence discriptor
      integer, parameter :: nprelim_seq_descr=312211
!     BUFR workspace
      real, allocatable :: values(:)

!     Local variables
!     first           - switch used to open input file upon the first call
      logical :: first
      save :: first, iobs, iunit
      data first /.true./


!     -----------------------------------------------------------------
!*    0.  Initialize constants and variables.

      nbytpw=jbpw/8
      eps=10.E-10

!     -----------------------------------------------------------------
!*    1.  Open file containing bufr data.

      if (first) then
         write(*,*)'Opening BUFR file ',infile(1:index(infile,' ')-1)
         return_code=0
         call pbopen(iunit,infile(1:index(infile,' ')-1),
     &        'r',return_code)
         if (return_code.eq.-1) stop 'Open failed'
         if (return_code.eq.-2) stop 'Invalid input file name'
         if (return_code.eq.-3) stop 'Invalid open mode specified'
         iobs=0
         first = .false.
      endif

!     -----------------------------------------------------------------
!*    2.  Read BUFR message.

      ierr=0
      kbufl=0
      iret=0
      call pbbufr(iunit,kbuff,jbyte,kbufl,iret)

      if(iret.eq.-1) then
         write(*,*)'Reached the end of input file ',
     &        infile(1:index(infile,' ')-1)
         write(*,*)'Number of subsets     ',iobs
         write(*,*)'Number of messages    ',n-1
         call pbclose(iunit,iret)
         write(*,*) 'Closing file...'
         if(iret/=0) print*,'after pbclose, iret=', iret
         leof = .true.
         return
      end if
      if(iret.eq.-2) stop 'File handling problem'
      if(iret.eq.-3) stop 'Array too small for product'

!     write(*,*)'--------Read 50 km QSCAT BUFR message--------', n

!*    2.1  Check if we want to use this message

      if (n <= nskip) return
      if (n == nskip+nmess) then
         call pbclose(iunit,iret)
         write(*,*) 'Closing file...'
         if(iret/=0) print*,'after pbclose, iret=', iret
         leof = .true.
         return
      endif
!     -----------------------------------------------------------------
!*    3.  Expand BUFR message.

      KBUFW=KBUFL/nbytpw+1
      CALL BUS012(KBUFW,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
      IF(KERR.NE.0) THEN
         PRINT*,'Error in BUS012: ',KERR
         PRINT*,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
         KERR=0
         stop 'Stopping.'
      END IF

!*    Make workspace for BUFR expansion

c     If this message has more than one subset, divide the
c     work space into equal-sized pieces of length KEL.
c     For QuikSCAT 50km, there will usually be 38 subsets.

      nsubsets = KSUP(6)
      allocate(values(np*nsubsets))
      KEL=np
      CALL BUFREX(KBUFW,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2,
     1            KSEC3 ,KSEC4, KEL,CNAMES,CUNITS,KVALS,
     2            VALUES,CVALS,IERR)
      iobs=iobs+ksec3(3)

!     print*, 'KBUFW =', KBUFW
!     print*, 'KSEC0 =', KSEC0
!     print*, 'KSEC1 =', KSEC1

      CALL BUSEL(JELEM,KTDLST,JELEM,KTDEXP,KERR)

!     print*,'ktdlst(1) =', ktdlst(1)

!     -----------------------------------------------------------------
!*    4.  Store BUFR data values in QSCAT MGDR storage arrays.

!*    4.1  Initialize Storage arrays

      WVC_Row_Time              = ' '
      Rev_Number                = 0
      WVC_Row                   = 0

      WVC_Lat(:)                = 0.
      WVC_Lon(:)                = 0.
      Model_Speed(:)            = 0.
      Model_Dir(:)              = 0.
      Sigma0_In_Cell(:)         = 0
      WVC_Quality_Flag(:)       = 0
      Num_Ambigs(:)             = 0
      WVC_Selection(:)          = 0
      MP_bias(:)                = 0.

      Sigma0_Lat(:,:,:)           = 0.
      Sigma0_Lon(:,:,:)           = 0.
      Sigma0_Azimuth(:,:,:)       = 0.
      Sigma0_Incidence(:,:,:)     = 0.
      Sigma0(:,:,:)               = 0.
      Kp_Alpha(:,:,:)             = 0.
      Kp_Beta(:,:,:)              = 0.
      Kp_Gamma(:,:,:)             = 0.
      Sigma0_Qual_Flag(:,:,:)     = 0
      Sigma0_Mode_Flag(:,:,:)     = 0
      Sigma0_Surface_Flag(:,:,:)  = 0
      Sigma0_Atten_Value(:,:,:)   = 0.
      K_Polar(:,:,:)              = 0

      MP_Rain_Index(:,:)          = 0.
      NOF_Rain_Index(:,:)         = 0.
      Rn(:,:)                     = 0.

      Wind_Speed(:,:)           = 0.
      Wind_Dir(:,:)             = 0.
      Wind_Speed_Err(:,:)       = 0.
      Wind_Dir_Err(:,:)         = 0.
      Max_Likelihood_Est(:,:)   = 0.

!*    4.2  Store BUFR values array in MGDR Storage Arrays
      
      if(ktdlst(1) == nprelim_seq_descr) then

!     Preliminary BUFR data 

      call OULAN_MAP_BUFR_QUIKSCAT (values,np,nsubsets,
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

      else
        stop 'wrong BUFR sequence descriptor'
      endif

      deallocate (values)

      end

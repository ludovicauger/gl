      subroutine read_qscat25kmbufr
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

!
!
!     PURPOSE:
!
!        Read one 25 km QSCAT BUFR message and return MGDR storage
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
!          call pbopen                      |  from ECMWF BUFR software
!          call pbbufr                      |  from ECMWF BUFR software
!          call bus012                      |  from ECMWF BUFR software
!          call bufrex                      |  from ECMWF BUFR software
!          call map_bufr_seq_312026_to_mgdr | from AER
!          call map_bufr_seq_312028_to_mgdr | from AER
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
!          F. Guillaume  METEO FRANCE 12/11/09
!               check for memory allocations
!     -----------------------------------------------------------------

      USE QINVERT, ONLY : Sat_motion

      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)

!     NumberWindVectorCells, NumberBeams, MaximumWINDs for
!     QSCAT MGDR Data Storage Arrays (25km)

      integer, parameter :: nwvc=76
      integer, parameter :: nb=4
      integer, parameter :: mwind=4
      integer, parameter :: mtb=2

!     Interface arguments.

      character *256, intent(in)  :: infile
      integer,        intent(in)  :: n
      integer,        intent(in)  :: nskip, nmess

      character *24,  intent(out) :: WVC_Row_Time

      real, intent(out)           :: Cross_Track_Res,
     &              Along_Track_Res

      real, dimension(nwvc), intent(out) ::
     &              WVC_Lat, WVC_Lon, Model_Speed, Model_Dir,
     &              MP_Rain_Index, Tb_Mean_H, Tb_Mean_V, Tb_StdDev_H,
     &              Tb_StdDev_V, Tb_Rain_Rate, Tb_Attenuation

      real, dimension(mwind,nwvc), intent(out) ::
     &              Wind_Speed, Wind_Dir,
     &              Wind_Speed_Err, Wind_Dir_Err,
     &              Max_Likelihood_Est

      real, dimension(nb,nwvc), intent(out) ::
     &              Sigma0_Lat, Sigma0_Lon,
     &              Sigma0_Azimuth, Sigma0_Incidence,
     &              Sigma0, Kp_Alpha, Kp_Beta,
     &              Kp_Gamma, Sigma0_Atten_Value

      real, dimension(nb,nwvc) :: Sigma0_Variance_QC

      integer, intent(out) ::    Rev_Number, WVC_Row, Satellite_ID, 
     & Instrument_ID,
     &              GMF_ID, Software_ID

      integer, dimension(nwvc), intent(out) ::
     &              WVC_Quality_Flag, WVC_Selection,
     &              WVC_Col, Num_Ambigs,
     &              Sigma0_In_Cell, Num_Fore_Inner,
     &              Num_Fore_Outer, Num_Aft_Inner,
     &              Num_Aft_Outer,
     &              NOF_Rain_Index,
     &              Num_Tb_H,
     &              Num_Tb_V

      integer, intent(out) :: Time_to_Edge


      integer, dimension(nb,nwvc), intent(out) ::
     &              Sigma0_Surface_Flag,
     &              Sigma0_Qual_Flag,
     &              Sigma0_Mode_Flag,
     &              K_Polar

      logical, intent(out) :: lrainybufr
      logical, intent(inout) :: leof

!     BUFR parameters and arrays
      PARAMETER(JSUP =  9,JSEC0=   3,JSEC1= 40,JSEC2= 4096 ,JSEC3=    4,
     1          JSEC4=   2,JELEM=20000,JSUBS=400,JCVAL=150 ,JBUFL=20000,
     2          JBPW =  32,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT=1200,
     3          JKEY=46,JBYTE=80000)

      PARAMETER (KELEM=20000)
      PARAMETER (KVALS=80000)

      INTEGER KBUFF(JBUFL)
      INTEGER KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
      INTEGER KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER KEY  (JKEY)

      INTEGER KTDLST(JELEM),KTDEXP(JELEM)

      CHARACTER*64 CNAMES(KELEM)
      CHARACTER*24 CUNITS(KELEM)
      CHARACTER*80 CVALS(KVALS)

!     Preliminary data BUFR sequence discriptor
      integer, parameter :: nprelim_seq_descr=312026
!     Rainy data BUFR sequence discriptor
      integer, parameter :: nrainy_seq_descr=312028
!     NumberParameters_IDentification
      integer, parameter :: npid=26
!     NumberParameters_RAIN
      integer, parameter :: nprain=4
!     NumberParameters_WIND
      integer, parameter :: npwind=5
!     NumberParametersTB
      integer, parameter :: nptb=4
!     NumberParameters_Sigma0
      integer, parameter :: nps0=14
!     NumberParameters
!     For non-rainy BUFR, np is a bit overdimensioned,
!     but that does not cause any harm.
      integer, parameter ::
     & np=npid+nprain+npwind*mwind+nptb*mtb+nb*(1+nps0)
!     BUFR workspace
      real, allocatable :: values(:)

!     Local variables
!     first           - switch used to open input file upon the first call
      logical :: first
      save :: first, iobs, iunit
      data first /.true./

      integer :: iretalloc

!     -----------------------------------------------------------------
!*    0.  Initialize constants and variables.

      nbytpw=jbpw/8
      eps=10.E-10
      OSEC3=.FALSE.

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

!     write(*,*)'--------Read 25 km QSCAT BUFR message--------', n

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
c     For QuikSCAT, there will usually be 76 subsets.

      nsubsets = KSUP(6)
      allocate(values(np*nsubsets),STAT=iretalloc)
      if (iretalloc /= 0) stop 'Cannot allocate memory for values.'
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
      Time_to_Edge              = 0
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

      Sigma0_Lat(:,:)           = 0.
      Sigma0_Lon(:,:)           = 0.
      Sigma0_Azimuth(:,:)       = 0.
      Sigma0_Incidence(:,:)     = 0.
      Sigma0(:,:)               = 0.
      Kp_Alpha(:,:)             = 0.
      Kp_Beta(:,:)              = 0.
      Kp_Gamma(:,:)             = 0.
      Sigma0_Qual_Flag(:,:)     = 0
      Sigma0_Mode_Flag(:,:)     = 0
      Sigma0_Surface_Flag(:,:)  = 0
      Sigma0_Atten_Value(:,:)   = 0.
      K_Polar(:,:)              = 0
      Sigma0_Variance_QC(:,:)   = 0.

      MP_Rain_Index(:)          = 0.
      NOF_Rain_Index(:)         = 0.
      Tb_Mean_H(:)              = 0.
      Tb_Mean_V(:)              = 0.
      Tb_StdDev_H(:)            = 0.
      Tb_StdDev_V(:)            = 0.
      Num_Tb_H(:)               = 0.
      Num_Tb_V(:)               = 0.
      Tb_Rain_Rate(:)           = 0.
      Tb_Attenuation(:)         = 0.

      Wind_Speed(:,:)           = 0.
      Wind_Dir(:,:)             = 0.
      Wind_Speed_Err(:,:)       = 0.
      Wind_Dir_Err(:,:)         = 0.
      Max_Likelihood_Est(:,:)   = 0.

!*    4.2  Store BUFR values array in MGDR Storage Arrays

      if(ktdlst(1) == nprelim_seq_descr) then

!     Preliminary BUFR data 

      lrainybufr = .false.

      call map_bufr_seq_312026_to_mgdr (values,np,nsubsets,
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

      elseif (ktdlst(1) == nrainy_seq_descr) then

!     Rainy data BUFR sequence discriptor

      lrainybufr = .true.

      call map_bufr_seq_312028_to_mgdr (values,np,nsubsets,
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
     o     Tb_Mean_H,
     o     Tb_Mean_V,
     o     Tb_StdDev_H,
     o     Tb_StdDev_V,
     o     Num_Tb_H,
     o     Num_Tb_V, 
     o     Tb_Rain_Rate,
     o     Tb_Attenuation,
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
     o     K_Polar,
!    o     Sigma0_Variance_QC,
     o     Time_to_Edge )

      else
        stop 'wrong BUFR sequence descriptor'
      endif

      deallocate (values)

      end

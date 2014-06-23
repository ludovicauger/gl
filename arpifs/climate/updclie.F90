SUBROUTINE UPDCLIE(PTSTEP)

!**** *UPDCLIE*

!     PURPOSE.
!     --------

!     Updates the climatological data 
!     (ECMWF version, distributed or shared memory)

!**   INTERFACE.
!     ----------

!     CALL UPDCLIE(...)

!        Explicit arguments :
!        --------------------
!        PTSTEP: TIME STEP

!     METHOD.
!     -------

!     Reads the time-varying climate fields (currently SST and albedo
!     only). Two options are possible: a) time interpolation (in which
!     the input file contains monthly fields) whereby for a given day,
!     the value is interpolated linearly between the 15th of the nearest
!     months; b) No time interpolation, the most recent fields are used.
!     Values for all months are on unit NUNITC. Special care is taken
!     when transition between sea and sea-ice occurs.

!     If the OASIS coupler is active, SST and sea ice data are taken
!     from OASIS, and not read from the climate files.

!     EXTERNALS.
!     ----------

!     UPDCAL

!     AUTHORS.
!     --------
!        P. VITERBO (ECMWF) APR 94.  (based on M. DEQUE  routine UPDCLI)

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        T.Stockdale   08-Feb-2005 Initial sea-ice to OASIS
!        T.Stockdale   31-Mar-2005 Ocean surface currents from OASIS
!        M.Hamrud      26-Apr-2006 Replace old routine by MPL_BROADCAST
!        JJMorcrette   20060605    MODIS albedo
!        M.Hamrud      01-Jul-2006 Revised surface fields
!        J.J.Morcrette   20060925  DU, BC, OM, SU, VOL, SOA climatological fields
!        S. Boussetta/G.Balsamo      May 2009   (Add variable LAI)
!        K. Yessad (Oct 2009): use DISGRID for DM-communications
!        R. El Khatib : 23-Apr-2010 use disgrid_mod instead of disgrid
!        G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!        T. Wilhelmsson 19-Aug-2011 Switch to GRIB_API
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!        JJMorcrette   20130730 15-variable aerosol model + oceanic DMS
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOERAD   , ONLY : LPERPET
USE YOEPHY   , ONLY : LECURR, LEOCWA, LEOCCO, LE4ALB, LEOCML, LEOCLAKE, &
 &  LEOBC, LEOBCICE, RNORTHML, RSOUTHML, REASTML, RWESTML, INVML
USE YOMCST   , ONLY : RDAY, RTT, RPI
USE YOMCT0   , ONLY : NSTOP, CNMEXP, LTWOTL
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMLUN   , ONLY : NULOUT, NULCO, NULERR
USE YOMMCC   , ONLY : NCLIMR, NCLIGC, NDIFC, NJDCR, NP1, NP2, NUNITC, CLIMR, &
 & LMCC04, LMCCIEC, NOACOMM, LMCCICEIC, LNEMOCOUP, NJDCR1, OCEANBC, ZLAKE
USE YOMCOU   , ONLY : NCULF
USE YOMMP0   , ONLY : MYPROC
USE YOMMSC   , ONLY : NINTLEN, NREALEN
USE YOMRIP   , ONLY : NINDAT, NSTADD
USE YOM_YGFL , ONLY : YGFL
USE SURFACE_FIELDS_MIX, ONLY : YRSURF
USE MPL_MODULE, ONLY : MPL_BROADCAST, MPL_BARRIER
USE DISGRID_MOD, ONLY : DISGRID_SEND, DISGRID_RECV
USE GRIB_API

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILMOIS(12),IDM(3)
INTEGER(KIND=JPIM) :: IINFO(10000,NCLIMR+2)
INTEGER(KIND=JPIM) :: ILOENG(YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZBUF (YRGEM%NGPTOTG), ZBC(YRGEM%NGPTOTG)
REAL(KIND=JPRB) :: ZSST (YRGEM%NGPTOTG), ZICE (YRGEM%NGPTOTG)
REAL(KIND=JPRB) :: ZUCURR (YRGEM%NGPTOTG), ZVCURR (YRGEM%NGPTOTG)
REAL(KIND=JPRB) :: ZINIICE(YRGEM%NGPTOT)  , ZINIICEG(YRGEM%NGPTOTG,1)
REAL(KIND=JPRB) :: ZREAL(YRDIM%NDLON*YRDIM%NDGLG)
CHARACTER :: CLNOMF*13
CHARACTER :: CLNOMF1*13
CHARACTER :: CLFIELD*8
CHARACTER :: CLEVTY*20,CLREPRT*20
LOGICAL :: LLICEO(0:YRGEM%NGPTOT),LLICEN(0:YRGEM%NGPTOT)

INTEGER(KIND=JPIM) :: IA, IA0, IADD, IAE, IAN, ICCYY0, ICCYYE,&
 & ICLIM, ICOU, ID, IDIF, IDIFD, IDUMY, IEND, &
 & IEXTRA, IFIRST, IGRIB, IDGNH, IFIRST1, IGRIB1, &
 & IIM1, IIM2, IJ0, IJDCR, IJE, IJOUR, &
 & IJT1, IJT2, IJUL, IJUL0, IJUL1, IJUL2, IJULE, &
 & IM, IM0, IME, IMM0, IMME, IMOIS, IMT1, &
 & IPAR31, IPAR139, IPAR174, IPARAM, IPARAM1, IPARAM2, &
 & IPARAM3, IPARAM4, IPAR131, IPAR132, JGRIBC, IPARMAL, &
 & IBL, &
 & IRET, IRET1, IST, ISTADDE, &
 & ITAG, ITIM, ITIME, &
 & IYYM0, IYYMD, IZTE, J, JCL, JCL1,  JF, JGL, &
 & JM, JROF, JSTGLO, JTIM, JY, II, ISST1, ISST2, ICSTEP, ISTEP, JL, ISECND, &
 & ICLIMT

LOGICAL :: LLFIRST, LLFOUND, LLREAD, LLREAD1, LLDONE
INTEGER(KIND=JPIM),SAVE :: IDATEREF=0, IUNITC=0, IUNITC1=0
INTEGER(KIND=JPIM) :: IDATE, IBITMAP

REAL(KIND=JPRB) :: ZPOID1, ZPOID2, ZTS, ZCI, ZDSST0
REAL(KIND=JPRB) :: ZCU, ZCV
REAL(KIND=JPRB) :: ZRTFREEZSICE,ZRTMELTSICE,ZRCIMIN
REAL(KIND=JPRB) :: ZR2D, ZLAT, ZLAT1, ZLAT2, ZLON, ZLON1, ZLON2,  ZW
REAL(KIND=JPRB) :: ZSTL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "surf_inq.h"

#include "abor1.intfb.h"
#include "updcal.intfb.h"
#include "gathergpf.intfb.h"

#include "fcttim.func.h"

!     ------------------------------------------------------------------

DATA LLFIRST /.TRUE./

!     ------------------------------------------------------------------
ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NHTYP=>YRGEM%NHTYP, NGPTOT=>YRGEM%NGPTOT, &
 & NLOENG=>YRGEM%NLOENG, &
 & NDGLG=>YRDIM%NDGLG, NDLON=>YRDIM%NDLON, NDGNH=>YRDIM%NDGNH, &
 & NPROMA=>YRDIM%NPROMA, &
 & NACTAERO=>YGFL%NACTAERO, &
 & SP_OM=>YRSURF%SP_OM, YSP_SB=>YRSURF%YSP_SB, SD_VF=>YRSURF%SD_VF, &
 & SP_RR=>YRSURF%SP_RR, YSP_RR=>YRSURF%YSP_RR, YSD_VF=>YRSURF%YSD_VF, &
 & SP_SB=>YRSURF%SP_SB, YSP_OM=>YRSURF%YSP_OM)
IF (LHOOK) CALL DR_HOOK('UPDCLIE',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------

CALL SURF_INQ(PRTFREEZSICE=ZRTFREEZSICE,PRTMELTSICE=ZRTMELTSICE,&
 & PRCIMIN=ZRCIMIN)  

!*    1.1 Calendar

IJ0=NDD(NINDAT)
IM0=NMM(NINDAT)
IA0=NCCAA(NINDAT)
CALL UPDCAL(IJ0,IM0,IA0,NSTADD,IJOUR,IMOIS,IAN,ILMOIS,NULOUT)
IF(IJOUR > 15)THEN
  IMT1=IMOIS
  IJT1=15
  IJT2=15+ILMOIS(IMT1)
ELSE
  IMT1=1+MOD(IMOIS+10,12)
  IJT1=15-ILMOIS(IMT1)
  IJT2=15
ENDIF

IEXTRA=0
IF (LEOCLAKE) THEN
 IEXTRA=2
ENDIF

!*
!     2. OPEN AND SCAN THE FILE, IF CLIMATE FIELDS REQUIRED
!     -----------------------------------------------------

!*    2.1 OPEN CLIMATE FILE

SCANIF:IF(NCLIMR >= 1.AND.LLFIRST) THEN

  MYPROCIF: IF (MYPROC == 1) THEN

! ONLY PROCESSOR 1 SHOULD OPEN 

    CLNOMF='ICMCL'//CNMEXP(1:4)//'INIT'
    WRITE(NULOUT,*) ' READ CLIMATE FIELDS FROM GRIB '
    WRITE(NULOUT,*) ' INITIAL DATA TO BE READ FROM FILE ',CLNOMF  
    CALL GRIB_OPEN_FILE(IUNITC,CLNOMF,'r',IRET)
    IF(IRET /= GRIB_SUCCESS) THEN
      WRITE(NULERR,'(A,I2)')'UPDCLIE: PROBLEM IN GRIB_OPEN_FILE, IRET=',IRET
      CALL ABOR1('UPDCLIE: PROBLEM IN GRIB_OPEN_FILE')
    ENDIF

    IF (LEOBC.OR.LEOBCICE) THEN
      CLNOMF1='ICMBC'
      WRITE(NULOUT,*) 'ICMBC OPEN'
      CALL GRIB_OPEN_FILE(IUNITC1,CLNOMF1,'r',IRET1)
      IF(IRET1 /= GRIB_SUCCESS) THEN
         WRITE(NULERR,'(A,I2)')'UPDCLIE: PROBLEM IN ICMBC PBOPEN, IRET1=',IRET1
         CALL ABOR1('UPDCLIE: PROBLEM IN GRIB_OPEN_FILE')
      ENDIF
      WRITE(UNIT=NULOUT,FMT='(A)') ' READ BC FIELDS FROM GRIB.'
    ENDIF


!*    2.2 READ, DECODE HEADERS, CHECK THE FIELDS AND POSITIONS THE FILE

    SCAN: DO JTIM=1,10000
      DO JCL=1,NCLIMR+IEXTRA
        CALL GRIB_NEW_FROM_FILE(IUNITC,IGRIB,IRET)
        IF(IRET == GRIB_END_OF_FILE) THEN
          ITIM=JTIM-1
          EXIT SCAN
        ELSEIF(IRET /= GRIB_SUCCESS) THEN
          WRITE(NULERR,'(A,I2)')'UPDCLIE: PROBLEM IN GRIB_NEW_FROM_FILE, IRET=',IRET
          CALL ABOR1('UPDCLIE: PROBLEM IN GRIB_NEW_FROM_FILE')
        ENDIF
        CALL GRIB_GET(IGRIB,'ifsParam',IPARAM)
        CALL GRIB_GET(IGRIB,'dataDate',IYYMD)
        WRITE(NULOUT,'(A,I3,A,I8.8,A)')&
         & 'UPDCLIE: PARAMETER ',IPARAM, ' FOR DATE ',IYYMD,' FOUND IN CLIMATE FILE'  
        CALL GRIB_GET(IGRIB,'typeOfLevel',CLEVTY)
        CALL GRIB_GET(IGRIB,'gridType',CLREPRT)
        CALL GRIB_GET(IGRIB,'N',IDGNH)

!      check some parameters

        IF (TRIM(CLREPRT) /= 'regular_gg' .AND. TRIM(CLREPRT) /= 'reduced_gg') THEN
          WRITE(NULERR,*) 'UPDCLIE: UNEXPECTED DATA REPRESENTATION TYPE',CLREPRT
          CALL ABOR1(' UPDCLIE:INVALID DATA REPRESENTATION TYPE')
        ENDIF
        IF(IDGNH /= NDGNH) THEN
          WRITE(NULERR,*) 'UPDCLIE: RESOLUTION OF MODEL ',NDGNH,', OF INITIAL DATA ',IDGNH  
          CALL ABOR1(' UPDCLIE : INVALID DATA RESOLUTION')
        ENDIF
        IF(TRIM(CLEVTY) /= 'surface' .AND. TRIM(CLEVTY) /= 'depthBelowLandLayer') THEN
          WRITE(NULERR,*) 'UDPCLIE:  UNEXPECTED LEVEL TYPE ', CLEVTY
          CALL ABOR1(' UPDCLIE : INVALID LEVEL TYPE')
        ENDIF

        IF( NHTYP /= 0 )THEN
          CALL GRIB_GET(IGRIB,'pl',ILOENG)
          DO JGL=1,NDGLG
            IF( NLOENG(JGL) /= ILOENG(JGL) )THEN
              WRITE(NULERR,*) ' UPDCLIE :'
              WRITE(NULERR,*) ' INCONSISTENT REDUCED GRID'
              WRITE(NULERR,*) ' IN MODEL ',(NLOENG(J),J=1,NDGLG)
              WRITE(NULERR,*) ' IN FILE  ',(ILOENG(J),J=1,NDGLG)
              CALL ABOR1(' UPDCLIE : INCONSISTENT REDUCED GRID')
            ENDIF
          ENDDO
        ENDIF

        CALL GRIB_RELEASE(IGRIB)

!      record/communicate field index

        IF( NCLIGC(JCL) == IPARAM )THEN
          IINFO(JTIM,JCL)=IYYMD
        ELSE
          WRITE(NULERR,'("UPDCLIE: SKIPPING OVER FIELD,",&
           & "GRIB CODE=",I3)') IPARAM  
          WRITE(NULERR,'("UPDCLIE: EXPECTED FIELD,",&
           & "GRIB CODE=",I3)') NCLIGC(JCL)
          CALL ABOR1(' UPDCLIE : UNEXPECTED FIELD')
        ENDIF
      ENDDO
    ENDDO SCAN

! Check fields come in a consistent order and position file at the
!   right place

    ITIME=NINT(PTSTEP)
    IF (LTWOTL) THEN
      IZTE=NINT(PTSTEP*(REAL(NSTOP,JPRB)+0.5_JPRB))
    ELSE
      IZTE=ITIME*NSTOP
    ENDIF

!--
    IF (LPERPET) THEN
      ISECND=IZTE/NINT(RDAY)
      IZTE=IZTE-ISECND*NINT(RDAY)
    ENDIF
!--

    ISTADDE=IZTE/NINT(RDAY)
    CALL UPDCAL(IJ0,IM0,IA0,ISTADDE,IJE,IME,IAE,ILMOIS,NULOUT)
    IF (LMCCIEC) THEN
      IF (IJOUR > 15) THEN
        ICCYY0=IAN
        IMM0=IMOIS
      ELSE
        IMM0=1+MOD(IMOIS+10,12)
        IF (IMM0 == 12) THEN
          ICCYY0=IAN-1
        ELSE
          ICCYY0=IAN
        ENDIF
      ENDIF
      IF (IJE > 15) THEN
        IMME=1+MOD(IME,12)
        IF (IMME == 1) THEN
          ICCYYE=IAE+1
        ELSE
          ICCYYE=IAE
        ENDIF
      ELSE
        ICCYYE=IAE
        IMME=IME
      ENDIF

! Locates the first field needed

      IYYM0=IMM0+100*ICCYY0
      LLFOUND=.FALSE.
      DO J=1,ITIM
        IF (IYYM0 == IINFO(J,1)/100) THEN
          IFIRST=J
          IADD=IINFO(J,1)
          LLFOUND=.TRUE.
          EXIT
        ENDIF
      ENDDO
      IF (.NOT.LLFOUND) THEN
        CALL ABOR1(' UPDCLIE : FIRST FILE NOT FOUND')
      ENDIF

! Check all fields in the right time order

      ICOU=IFIRST
      DO JY=ICCYY0,ICCYYE
        IF (JY == ICCYY0) THEN
          IIM1=IMM0
        ELSE
          IIM1=1
        ENDIF
        IF (JY == ICCYYE) THEN
          IIM2=IMME
        ELSE
          IIM2=12
        ENDIF
        DO JM=IIM1,IIM2
          IDUMY=JM+100*JY
          DO JCL=1,NCLIMR+IEXTRA
            IF (IDUMY /= IINFO(ICOU,JCL)/100) THEN
              WRITE(NULERR,'(A,I4,A,I6.6,A)')&
               & 'UPDCLIE: FIELD ',NCLIGC(JCL),' NOT FOUND FOR ',&
               & IDUMY,'00'  
              CALL ABOR1(' UPDCLIE : FIELD NOT FOUND')
            ENDIF
          ENDDO
          ICOU=ICOU+1
        ENDDO
      ENDDO
      IDIF=-999
      IJDCR=-999

    ELSE

! Locates the first field needed

      IJUL0=RJUDAT(IAN,IMOIS,IJOUR)
      DO J=1,ITIM
        IA=NCCAA(IINFO(J,1))
        IM=NMM(IINFO(J,1))
        ID=NDD(IINFO(J,1))
        IJUL=RJUDAT(IA,IM,ID)
        IF (IJUL > IJUL0) THEN
          IF (J == 1) THEN
            WRITE(NULERR,'(A,I8.8)')&
             & 'UPDCLIE: FIRST FILE IS FOR ',IINFO(J,1)  
            CALL ABOR1(' UPDCLIE : FIRST FILE NEEDED NOT FOUND')
          ENDIF
          IFIRST=J-1
          IADD=IINFO(IFIRST,1)
          EXIT
        ENDIF
      ENDDO

! Check all fields in the right time order

      IA=NCCAA(IINFO(IFIRST,1))
      IM=NMM(IINFO(IFIRST,1))
      ID=NDD(IINFO(IFIRST,1))
      IJUL1=RJUDAT(IA,IM,ID)
      IJDCR=IJUL1
      IA=NCCAA(IINFO(IFIRST+1,1))
      IM=NMM(IINFO(IFIRST+1,1))
      ID=NDD(IINFO(IFIRST+1,1))
      IJUL2=RJUDAT(IA,IM,ID)
      IDIF=IJUL2-IJUL1
      IF (NCLIMR > 1) THEN
        DO JCL=2,NCLIMR+IEXTRA
          IA=NCCAA(IINFO(IFIRST,JCL))
          IM=NMM(IINFO(IFIRST,JCL))
          ID=NDD(IINFO(IFIRST,JCL))
          IJUL1=RJUDAT(IA,IM,ID)
          IA=NCCAA(IINFO(IFIRST+1,JCL))
          IM=NMM(IINFO(IFIRST+1,JCL))
          ID=NDD(IINFO(IFIRST+1,JCL))
          IJUL2=RJUDAT(IA,IM,ID)
          IDIFD=IJUL2-IJUL1
          IF (IDIFD /= IDIF) THEN
            WRITE(NULERR,'(A,2I20,A,I4)')&
             & 'UPDCLIE: JULIAN DAYS ',IJUL1,IJUL2,' FOR FIELD '&
             & ,NCLIGC(JCL)  
            WRITE(NULERR,'(A,I2)')'UPDCLIE: DIFFERENCE EXPECTED ',IDIF
            CALL ABOR1(' UPDCLIE : IRREGULARLY SPACED FIELDS')
          ENDIF
        ENDDO
      ENDIF
      DO J=IFIRST+1,ITIM-1
        DO JCL=1,NCLIMR+IEXTRA
          IA=NCCAA(IINFO(J,JCL))
          IM=NMM(IINFO(J,JCL))
          ID=NDD(IINFO(J,JCL))
          IJUL1=RJUDAT(IA,IM,ID)
          IA=NCCAA(IINFO(J+1,JCL))
          IM=NMM(IINFO(J+1,JCL))
          ID=NDD(IINFO(J+1,JCL))
          IJUL2=RJUDAT(IA,IM,ID)
          IDIFD=IJUL2-IJUL1
          IF (IDIFD /= IDIF) THEN
            WRITE(NULERR,'(A,2I20,A,I4)')&
             & 'UPDCLIE: JULIAN DAYS ',IJUL1,IJUL2,' FOR FIELD '&
             & ,NCLIGC(JCL)  
            WRITE(NULERR,'(A,I2)')'UPDCLIE: DIFFERENCE EXPECTED ',IDIF
            CALL ABOR1(' UPDCLIE : IRREGULARLY SPACED FIELDS')
          ENDIF
        ENDDO
      ENDDO
      IJULE=RJUDAT(IAE,IME,IJE)
      DO JCL=1,NCLIMR+IEXTRA
        IA=NCCAA(IINFO(ITIM,JCL))
        IM=NMM(IINFO(ITIM,JCL))
        ID=NDD(IINFO(ITIM,JCL))
        IJUL2=RJUDAT(IA,IM,ID)
        IDIFD=IJULE-IJUL2
        IF (IDIFD > IDIF) THEN
          WRITE(NULERR,'(A)')'UPDCLIE: FILE TOO SHORTJULIAN DAYS '
          WRITE(NULERR,'(A,I20)')'UPDCLIE: FORECAST ENDS ',IJULE
          WRITE(NULERR,'(A,I20)')'UPDCLIE: CLIMATE DATA ENDS ',IJUL2
          WRITE(NULERR,'(A,I2)')'UPDCLIE: DIFFERENCE EXPECTED ',IDIF
          CALL ABOR1(' UPDCLIE : IRREGULARLY SPACED FIELDS')
        ENDIF
      ENDDO
    ENDIF

! Positions the file in the first field needed

    CALL GRIB_CLOSE_FILE(IUNITC,IRET)
    IF( IRET /= GRIB_SUCCESS )THEN
      CALL ABOR1(' UPDCLIE: ERROR ON GRIB_CLOSE_FILE')
    ENDIF
    CALL GRIB_OPEN_FILE(IUNITC,CLNOMF,'r')
    DO JTIM=1,10000*(NCLIMR+IEXTRA)
      CALL GRIB_NEW_FROM_FILE(IUNITC,IGRIB,IRET)
      IF(IRET /= GRIB_SUCCESS) THEN
        WRITE(NULERR,'(A,I2)')'UPDCLIE: PROBLEM IN GRIB_NEW_FROM_FILE, IRET=',IRET
        CALL ABOR1('UPDCLIE: PROBLEM IN GRIB_NEW_FROM_FILE')
      ENDIF
      CALL GRIB_GET(IGRIB,'dataDate',IYYMD)
      IF (IYYMD == IADD) THEN
        EXIT
      ELSE
        CALL GRIB_RELEASE(IGRIB) 
    ENDIF
   ENDDO

! Pack message

    IDM(1)=IDIF
    IDM(2)=IJDCR
    IDM(3)=IUNITC
  ENDIF MYPROCIF

! Broadcast

  ITAG=19591204
  CALL MPL_BROADCAST(IDM,KTAG=ITAG,KROOT=1,CDSTRING='UPDCLIE')

  NDIFC=IDM(1)
  NJDCR=IDM(2)
  NUNITC=IDM(3)

ENDIF SCANIF

!*    3. READ THE FILE, IF NEEDED.
!     -----------------------------

READIF: IF(NCLIMR >= 1) THEN

!* Decide if reading time

  IF (LMCCIEC) THEN
    IF (LLFIRST) THEN
      IDATEREF=0
      LLREAD=.TRUE.
      IFIRST=2
    ELSE
      IDATE=IAN*10000+IMOIS*100+IJOUR
      WRITE(NULOUT,*) 'IDATE=',IDATE,IDATEREF
      IF (IJOUR == 16 .AND. IDATE > IDATEREF) THEN
        LLREAD=.TRUE.
        IFIRST=1
      ELSE
        LLREAD=.FALSE.
        IFIRST=1
      ENDIF
    ENDIF
  ELSE
    IF (LLFIRST) THEN
      LLREAD=.TRUE.
      IFIRST=1
    ELSE
      IFIRST=1
      IJUL=RJUDAT(IAN,IMOIS,IJOUR)
      LLREAD=NJDCR == IJUL
    ENDIF
  ENDIF

IF (LEOBC.OR.LEOBCICE) THEN
 IF (LLFIRST) THEN
   LLREAD1=.TRUE.
   IFIRST1=1
   IJUL=RJUDAT(IAN,IMOIS,IJOUR)
   NJDCR1=IJUL
 ELSE
   IFIRST1=1
   IJUL=RJUDAT(IAN,IMOIS,IJOUR)
   LLREAD1=NJDCR1 == IJUL
 ENDIF
ELSE
    LLREAD1=.FALSE.
ENDIF

!*    3.1 READ, DECODE AND SELECT THE FIELDS

  IF (LLREAD) THEN
    FIRST: DO JF=1,IFIRST
      IF (LMCCIEC) THEN
        NP1=3-NP1
        NP2=3-NP2
      ELSE
        NJDCR=NJDCR+NDIFC
      ENDIF
      READ: DO JCL=1,NCLIMR+IEXTRA
        IPARAM=NCLIGC(JCL)
        IF (MYPROC == 1) THEN
          IF (.NOT. (LLFIRST.AND.JF==1.AND.JCL==1)) THEN
            CALL GRIB_NEW_FROM_FILE(IUNITC,IGRIB,IRET)
            IF(IRET /= GRIB_SUCCESS ) THEN
              WRITE(NULERR,'(A,I2)')'UPDCLIE: PROBLEM IN GRIB_NEW_FROM_FILE, IRET=',IRET
              CALL ABOR1('UPDCLIE: PROBLEM IN GRIB_NEW_FROM_INDEX')
            ENDIF
          ENDIF
          CALL GRIB_SET(IGRIB,'missingValue',19591204.0_JPRB)
          CALL GSTATS(1703,0)
          CALL GRIB_GET(IGRIB,'values',ZBUF)
          CALL GSTATS(1703,1)
          CALL GRIB_GET(IGRIB,'bitmapPresent',IBITMAP)
          IF(IBITMAP == 1.AND.IPARAM == 31.AND. .NOT. LEOCLAKE)THEN
            DO II=1,NGPTOTG
              IF(ZBUF(II) == 19591204.0_JPRB)THEN
                ZBUF(II)=0.0_JPRB
              ENDIF
            ENDDO
          ENDIF
          CALL GRIB_GET(IGRIB,'dataDate',IYYMD)
          CALL GRIB_RELEASE(IGRIB)

          WRITE(NULOUT,'(A,I3,A,I8.8,A)')&
           & 'UPDCLIE: PARAMETER ',IPARAM, ' FOR DATE ',&
           & IYYMD,' READ FROM CLIMATE FILE'  

          IDATEREF=IYYMD
        ENDIF

        ! DM communications.
        IF (MYPROC == 1) THEN
          IF ( JCL > NCLIMR .AND. LEOCLAKE ) THEN
             JCL1=JCL-NCLIMR
             CALL DISGRID_SEND(1,ZBUF,JCL,ZLAKE(:,NP2,JCL1))
          ELSE
             CALL DISGRID_SEND(1,ZBUF,JCL,CLIMR(:,NP2,JCL))
          ENDIF
        ELSE
          IF ( JCL > NCLIMR .AND. LEOCLAKE ) THEN
             JCL1=JCL-NCLIMR
             CALL DISGRID_RECV(1,1,ZLAKE(:,NP2,JCL1),JCL)
          ELSE
             CALL DISGRID_RECV(1,1,CLIMR(:,NP2,JCL),JCL)
          ENDIF
        ENDIF
        CALL MPL_BARRIER(CDSTRING='UPDCLIE')


! Synchronize IDATEREF
        ITAG=19591205
        CALL MPL_BROADCAST(IDATEREF,KTAG=ITAG,KROOT=1,CDSTRING='UPDCLIE')

      ENDDO READ
    ENDDO FIRST
  ENDIF

ENDIF READIF

IF ( LEOCLAKE ) THEN
  ICLIMT=NCLIMR+2
ELSE
  ICLIMT=NCLIMR
ENDIF


IF (LLREAD1) THEN
  NJDCR1=NJDCR1+1
  FIRST1: DO JF=1,IFIRST1
    READ1: DO JCL=1,2
      IF  (JCL == 1 ) THEN
        IPARAM=139
      ENDIF
      IF  (JCL == 2 ) THEN
         IPARAM=139
      ENDIF
      IF (MYPROC == 1) THEN
        CALL GRIB_NEW_FROM_FILE(IUNITC1,IGRIB1,IRET1)
        IF(IRET1 /= GRIB_SUCCESS) THEN
          WRITE(NULOUT,'(A,I2)')'UPDCLIE: PROBLEM IN ICMBC, IRET1=',IRET1
          CALL ABOR1('UPDCLIE: PROBLEM READING ICMBC')
        ENDIF
        CALL GRIB_GET(IGRIB1,'dataDate',IYYMD)
        WRITE(NULOUT,'(A,I8.8)')'UPDCLIE: READING ICMBC FOR DATE ',IYYMD
        CALL GSTATS(1703,0)
        CALL GRIB_GET(IGRIB1,'values',ZBC)
        CALL GSTATS(1703,1)
        CALL GRIB_RELEASE(IGRIB1) 
      ENDIF
      ! DM communications.
      IF (MYPROC == 1) THEN
        CALL DISGRID_SEND(1,ZBC,JCL,OCEANBC(:,JCL))
      ELSE
        CALL DISGRID_RECV(1,1,OCEANBC(:,JCL),JCL)
      ENDIF
      CALL MPL_BARRIER(CDSTRING='UPDCLIE')
! Synchronize IDATEREF
      ITAG=19591205
      CALL MPL_BROADCAST(IDATEREF,KTAG=ITAG,KROOT=1,CDSTRING='UPDCLIE')
    ENDDO READ1
  ENDDO FIRST1
ENDIF



!*    3.2  Read SST and ice mask from OASIS coupler, if needed

!   ECMWF convention from Cy22r2 onwards is that the ice field is passed
!   from OASIS as the fractional coverage (0.0 - 1.0). This differs
!   from the earlier CERFACS convention, which uses discrete values of
!   0.0, 1.0 and 2.0. Be careful not to use incompatible OASIS 
!   routines when coupling via this subroutine.

OASISGET: IF(LMCC04.AND.(NOACOMM/=5).AND.(.NOT.LNEMOCOUP)) THEN

!  Pass the initial ice field to OASIS, if requested

  IF(LLFIRST.AND.LMCCICEIC) THEN
! disable for restarts - not yet done

    DO JSTGLO=1,NGPTOT,NPROMA
      IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      IST=1
      IBL=(JSTGLO-1)/NPROMA+1
      DO JROF=1,IEND
        ZINIICE(JSTGLO+JROF-1)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)
      ENDDO
    ENDDO

    CALL GATHERGPF(ZINIICE,ZINIICEG,1,1)

    IF (MYPROC == 1) THEN
      ZREAL(:)=0.0_JPRB
      IF((NOACOMM <= 2).OR.(NOACOMM == 4)) THEN
        OPEN(UNIT=NULCO,FILE='flxatmos',FORM='UNFORMATTED',POSITION='REWIND')
      ENDIF
      DO JL=1,NGPTOTG
        ZREAL(JL)=ZINIICEG(JL,1)
      ENDDO
      IF((NOACOMM <= 2).OR.(NOACOMM == 4)) THEN
        WRITE(NULCO) 'IICEATMO'
        WRITE(NULCO) ZREAL
      ELSEIF(NOACOMM == 3) THEN
        CALL SVIPC_WRITE(NCULF(0),ZREAL,NDLON*NDGLG*NREALEN,IRET)
        IF(IRET <= 0) THEN
          WRITE(NULERR,*) 'SVIPC retcode is ',IRET
          CALL ABOR1('UPDCLIE: fatal error in SVIPC_WRITE')
        ELSE
          WRITE(NULOUT,*) 'SVIPC number of bytes written is ',IRET
        ENDIF
      ENDIF
      IF((NOACOMM == 2).OR.(NOACOMM == 4)) THEN
        CLOSE(NULCO)
      ENDIF

      WRITE(NULOUT,*) 'Initial sea-ice field written to coupling files'

      ISTEP=NSTEP
      IF((NOACOMM == 2).OR.(NOACOMM == 4)) THEN
        CALL PBWRITE(NCULF(0),ISTEP,NINTLEN,IRET)
        CALL PBFLUSH(NCULF(0))
        IF(IRET <= 0) THEN
          WRITE(NULERR,*) 'PBWRITE retcode is ',IRET
          CALL ABOR1('UPDCLIE: fatal error in PBWRITE')
        ELSE
          WRITE(NULOUT,*) 'PBWRITE number of bytes written is ',IRET
        ENDIF
        WRITE(NULOUT,*) 'OASIS signalled via pipes'
      ENDIF
    ENDIF

  ENDIF

!  Wait for OASIS to signal that SST fields are ready to read

  IF (MYPROC == 1) THEN
    IF(LLFIRST) THEN
      IF(NOACOMM == 2) THEN
        CALL PBREAD(NCULF(1),ICSTEP,NINTLEN,IRET)
        CALL PBREAD(NCULF(2),ICSTEP,NINTLEN,IRET)
      ELSEIF(NOACOMM == 3) THEN
!      Read of SST will be semaphored automatically
      ELSEIF(NOACOMM == 4) THEN
        IA=0
        ISST1=0
        ISST2=0
        LLDONE=.FALSE.
        DO WHILE (.NOT.LLDONE)
          IF(ISST1 == 0) CALL PBREAD(NCULF(1),ICSTEP,NINTLEN,IRET)
          IF(IRET > 0) ISST1=1
          IF(ISST2 == 0) CALL PBREAD(NCULF(2),ICSTEP,NINTLEN,IRET)
          IF(IRET > 0) ISST2=1
          IF(ISST1*ISST2 == 0) THEN
            IA=IA+1
            WRITE(NULOUT,*) 'Sleep ',IA*2,' seconds'
            CALL FLUSH(NULOUT)
            CALL SLEEP(IA*2)
            IF(IA > 30) THEN
              WRITE(NULOUT,*) 'Timed out waiting for coupler initial SST'
              CALL ABOR1('ABORT in UPDCLIE')
            ENDIF
          ELSE
            LLDONE=.TRUE.
          ENDIF
        ENDDO
      ENDIF
    ENDIF
  ENDIF

!  Read SST and sea-ice from OASIS

  IPARAM1=139
  IPARAM2=31
  IPARAM3=131
  IPARAM4=132

  IF(MYPROC == 1)THEN
    IF((NOACOMM == 2).OR.(NOACOMM == 4)) THEN
      OPEN(UNIT=NULCO,FILE='sstatmos',FORM='UNFORMATTED',POSITION='REWIND')
      READ(NULCO) CLFIELD
      IF(CLFIELD /= 'SSTATMOS')CALL ABOR1('UPDCLIE: wrong field in sstatmos')
      READ(NULCO) ZSST
      READ(NULCO) CLFIELD
      IF(CLFIELD /= 'ICEATMOS')CALL ABOR1('UPDCLIE: wrong field in sstatmos')
      READ(NULCO) ZICE
      IF (LECURR) THEN
        READ(NULCO) CLFIELD
        IF(CLFIELD /= 'UV_ATMOS')CALL ABOR1('UPDCLIE: wrong field in sstatmos')
        READ(NULCO) ZUCURR
        READ(NULCO) CLFIELD
        IF(CLFIELD /= 'VV_ATMOS')CALL ABOR1('UPDCLIE: wrong field in sstatmos')
        READ(NULCO) ZVCURR
      ENDIF
      CLOSE(NULCO)
    ELSEIF(NOACOMM == 3) THEN
      CALL SVIPC_READ(NCULF(1),ZSST,NGPTOTG*NREALEN,IRET)
      CALL SVIPC_READ(NCULF(2),ZICE,NGPTOTG*NREALEN,IRET)
      IF (LECURR) THEN
        CALL SVIPC_READ(NCULF(3),ZUCURR,NGPTOTG*NREALEN,IRET)
        CALL SVIPC_READ(NCULF(4),ZVCURR,NGPTOTG*NREALEN,IRET)
      ENDIF
      IF(IRET <= 0) THEN
        WRITE(NULERR,*) 'SVIPC retcode is ',IRET
        CALL ABOR1('UPDCLIE: fatal error in SVIPC_READ')
      ELSE
        WRITE(NULOUT,*) 'SVIPC number of bytes read is ',IRET
      ENDIF
    ELSE
      WRITE(NULERR,'("UPDCLIE: Not coded for NOACOMM=",I2)') NOACOMM
      CALL ABOR1('UPDCLIE: No code written')
    ENDIF
    WRITE(NULOUT,'("UPDCLIE: data read from OASIS")')
  ENDIF

  ! DM communications.
  IF(MYPROC == 1)THEN
    CALL DISGRID_SEND(1,ZSST,ICLIMT+1,CLIMR(1,NP2,NCLIMR+1))
    CALL DISGRID_SEND(1,ZICE,ICLIMT+2,CLIMR(1,NP2,NCLIMR+2))
    IF (LECURR) THEN
      CALL DISGRID_SEND(1,ZUCURR,ICLIMT+3,CLIMR(1,NP2,NCLIMR+3))
      CALL DISGRID_SEND(1,ZVCURR,ICLIMT+4,CLIMR(1,NP2,NCLIMR+4))
    ENDIF
  ELSE
    CALL DISGRID_RECV(1,1,CLIMR(1,NP2,NCLIMR+1),ICLIMT+1)
    CALL DISGRID_RECV(1,1,CLIMR(1,NP2,NCLIMR+2),ICLIMT+2)
    IF (LECURR) THEN
      CALL DISGRID_RECV(1,1,CLIMR(1,NP2,NCLIMR+3),ICLIMT+3)
      CALL DISGRID_RECV(1,1,CLIMR(1,NP2,NCLIMR+4),ICLIMT+4)
    ENDIF
  ENDIF
  CALL MPL_BARRIER(CDSTRING='UPDCLIE')

  NCLIGC(NCLIMR+1)=IPARAM1
  NCLIGC(NCLIMR+2)=IPARAM2
  IF (LECURR) THEN
    NCLIGC(NCLIMR+3)=IPARAM3
    NCLIGC(NCLIMR+4)=IPARAM4
  ENDIF

ENDIF OASISGET

OASIS3GET: IF(LMCC04.AND.(NOACOMM==5)) THEN
   WRITE(NULOUT,'(A)')'UPDCLIE: updating SST and ICE from OASIS3'
   IPARAM1=139
   IPARAM2=31
   IPARAM3=131
   IPARAM4=132
   IF(LLFIRST.AND.LMCCICEIC) THEN
      CALL ABOR1('LMCCICEIC does not work with OASIS3')
   ENDIF
#ifdef WITH_OASIS
   CALL GETOASIS3(NSTEP)
#endif
   NCLIGC(NCLIMR+1)=IPARAM1
   NCLIGC(NCLIMR+2)=IPARAM2
   IF (LECURR) THEN
      NCLIGC(NCLIMR+3)=IPARAM3
      NCLIGC(NCLIMR+4)=IPARAM4
   ENDIF
   
ENDIF OASIS3GET

  IF(LMCC04) THEN
    ICLIM=NCLIMR+2
    IF (LECURR) THEN
      ICLIM=NCLIMR+4
    ENDIF
  ELSE
    ICLIM=NCLIMR
  ENDIF

!  SST Tendencies (non single executable case)

IF (.NOT.LNEMOCOUP) THEN

  ! SST

  IF (LEOBC) THEN

    DO JCL=1,ICLIM
      IF (NCLIGC(JCL) == 139) EXIT
    ENDDO
    IPAR139=JCL
    DO JROF=1,NGPTOT
      CLIMR(JROF,NP2,IPAR139)=CLIMR(JROF,NP2,IPAR139)+OCEANBC(JROF,1)
    ENDDO

  ENDIF

  ! Ice cover

  IF (LEOBC.OR.LEOBCICE) THEN

    DO JCL=1,ICLIM
      IF (NCLIGC(JCL) == 31) EXIT
    ENDDO
    IPAR31=JCL
    DO JROF=1,NGPTOT
      CLIMR(JROF,NP2,IPAR31)=OCEANBC(JROF,2)
    ENDDO

  ENDIF

ENDIF


!
! LAKE CORRECTION
!  For OASIS coupling, we do the interpolation of
!  of monthly lake data here to get bit reproducible results when restarting.

! LAKE SST CORRECTION

IF (LEOCLAKE.AND..NOT.LNEMOCOUP) THEN

   IF (LMCCIEC) THEN
      ZPOID1=REAL(IJT2-IJOUR,JPRB)/REAL(IJT2-IJT1,JPRB)
      ZPOID2=1.0_JPRB-ZPOID1
   ENDIF

   DO JCL=1,ICLIM
     IF (NCLIGC(JCL) == 139) EXIT
      WRITE(NULOUT,*) 'NGLIGC',JCL,NCLIGC(JCL) 
   ENDDO
   IPAR139=JCL
   DO JSTGLO=1,NGPTOT,NPROMA
     IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
     IST=1
     IBL=(JSTGLO-1)/NPROMA+1
     DO JROF=1,IEND
       IF(LMCC04) THEN
         IF ( ZLAKE(JSTGLO+JROF-1,NP2,1) < 19591204.0_JPRB  ) THEN
           IF (LMCCIEC) THEN
             CLIMR(JSTGLO+JROF-1,NP2,IPAR139)=ZLAKE(JSTGLO+JROF-1,NP1,1)*ZPOID1 &
                &                            +ZLAKE(JSTGLO+JROF-1,NP2,1)*ZPOID2
           ELSE
             CLIMR(JSTGLO+JROF-1,NP2,IPAR139)=ZLAKE(JSTGLO+JROF-1,NP2,1)
           ENDIF
         ENDIF
       ELSE
         IF ( ZLAKE(JSTGLO+JROF-1,NP2,1) < 19591204.0_JPRB  ) THEN
           CLIMR(JSTGLO+JROF-1,NP1,IPAR139)=ZLAKE(JSTGLO+JROF-1,NP1,1)
           CLIMR(JSTGLO+JROF-1,NP2,IPAR139)=ZLAKE(JSTGLO+JROF-1,NP2,1)
         ENDIF
       ENDIF
     ENDDO
   ENDDO

! LAKE SEA ICE CORRECTION

   DO JCL=1,ICLIM
     IF (NCLIGC(JCL) == 31) EXIT
   ENDDO
   IPAR31=JCL
   DO JSTGLO=1,NGPTOT,NPROMA
     IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
     IST=1
     IBL=(JSTGLO-1)/NPROMA+1
     DO JROF=1,IEND
       IF(LMCC04) THEN
         IF ( ZLAKE(JSTGLO+JROF-1,NP2,2) < 19591204.0_JPRB  ) THEN
           IF (LMCCIEC) THEN
             CLIMR(JSTGLO+JROF-1,NP2,IPAR31)=ZLAKE(JSTGLO+JROF-1,NP1,2)*ZPOID1 &
                &                           +ZLAKE(JSTGLO+JROF-1,NP2,2)*ZPOID2
           ELSE
             CLIMR(JSTGLO+JROF-1,NP2,IPAR31)=ZLAKE(JSTGLO+JROF-1,NP2,2)
           ENDIF
         ENDIF
       ELSE
         IF ( ZLAKE(JSTGLO+JROF-1,NP2,2) < 19591204.0_JPRB  ) THEN
           CLIMR(JSTGLO+JROF-1,NP1,IPAR31)=ZLAKE(JSTGLO+JROF-1,NP1,2)
           CLIMR(JSTGLO+JROF-1,NP2,IPAR31)=ZLAKE(JSTGLO+JROF-1,NP2,2)
         ENDIF
       ENDIF
     ENDDO
   ENDDO

   ! CURRENT ARE SET TO 0.0 OVER LAKES.

  IF (LECURR) THEN

    DO JCL=1,ICLIM
      IF (NCLIGC(JCL) == 131) EXIT
    ENDDO
    IPAR131=JCL
    DO JCL=1,ICLIM
      IF (NCLIGC(JCL) == 132) EXIT
    ENDDO
    IPAR132=JCL
    DO JSTGLO=1,NGPTOT,NPROMA
      IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      IST=1
      IBL=(JSTGLO-1)/NPROMA+1
      DO JROF=1,IEND
        IF ( ZLAKE(JSTGLO+JROF-1,NP2,1) < 19591204.0_JPRB  ) THEN
          CLIMR(JSTGLO+JROF-1,NP2,IPAR131) = 0.0_JPRB
          CLIMR(JSTGLO+JROF-1,NP2,IPAR132) = 0.0_JPRB
        ENDIF
      ENDDO
    ENDDO

  ENDIF

ENDIF

!
!     4. TIME INTERPOLATION AND WRITING OF CLIMATE FIELDS
!     ---------------------------------------------------

IF (LMCCIEC) THEN
  ZPOID1=REAL(IJT2-IJOUR,JPRB)/REAL(IJT2-IJT1,JPRB)
  ZPOID2=1.0_JPRB-ZPOID1
ENDIF

DO JSTGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IST=1
  IBL=(JSTGLO-1)/NPROMA+1


! 174, albedo
  DO JCL=1,ICLIM
    IF (NCLIGC(JCL) == 174) EXIT
  ENDDO
  IPAR174=JCL
  DO JROF =1,IEND
    IF (LMCCIEC) THEN
      ZTS=CLIMR(JSTGLO+JROF-1,NP1,IPAR174)*ZPOID1 &
       & +CLIMR(JSTGLO+JROF-1,NP2,IPAR174)*ZPOID2  
    ELSE
      ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPAR174)
    ENDIF
    SD_VF(JROF,YSD_VF%YALBF%MP,IBL)    =ZTS
  ENDDO

!-- MODIS albedo grib codes 15, 16, 17, 18
  IF(LE4ALB) THEN
    DO JGRIBC=15,18
      IPARMAL=-1
      DO JCL=1,ICLIM
        IF (NCLIGC(JCL) == JGRIBC) THEN
          IPARMAL=JCL
          EXIT
        ENDIF
      ENDDO
      IF(IPARMAL > 0) THEN
        DO JROF =1,IEND
          IF (LMCCIEC) THEN
            ZTS=CLIMR(JSTGLO+JROF-1,NP1,IPARMAL)*ZPOID1 &
             & +CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)*ZPOID2  
          ELSE
            ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)
          ENDIF
          IF     (JGRIBC == 15) THEN
            SD_VF(JROF,YSD_VF%YALUVP%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 16) THEN
            SD_VF(JROF,YSD_VF%YALUVD%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 17) THEN
            SD_VF(JROF,YSD_VF%YALNIP%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 18) THEN
            SD_VF(JROF,YSD_VF%YALNID%MP,IBL)  =ZTS
          ENDIF
        ENDDO
      ENDIF
    ENDDO
  ENDIF

!-- LAI Low/High grib codes 66, 67
  DO JGRIBC=66,67
    IPARMAL=-1
    DO JCL=1,ICLIM
      IF (NCLIGC(JCL) == JGRIBC) THEN
        IPARMAL=JCL
        EXIT
      ENDIF
    ENDDO
    IF(IPARMAL > 0) THEN
      DO JROF =1,IEND
        IF (LMCCIEC) THEN
          ZTS=CLIMR(JSTGLO+JROF-1,NP1,IPARMAL)*ZPOID1 &
           & +CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)*ZPOID2  
        ELSE
          ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)
        ENDIF

        IF   (JGRIBC == 66) THEN
          SD_VF(JROF,YSD_VF%YLAIL%MP,IBL)  =ZTS
        ELSEIF (JGRIBC == 67) THEN
          SD_VF(JROF,YSD_VF%YLAIH%MP,IBL)  =ZTS
        ENDIF
      ENDDO
    ENDIF
  ENDDO


  IF(NACTAERO > 0) THEN
    DO JGRIBC=210031,210043
      IPARMAL=-1
      DO JCL=1,ICLIM
        IF (NCLIGC(JCL) == JGRIBC) THEN
          IPARMAL=JCL
          EXIT
        ENDIF
      ENDDO
      IF(IPARMAL > 0) THEN
        DO JROF =1,IEND
          IF (LMCCIEC) THEN
            ZTS=CLIMR(JSTGLO+JROF-1,NP1,IPARMAL)*ZPOID1 &
             & +CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)*ZPOID2  
          ELSE
            ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)
          ENDIF
          IF     (JGRIBC == 210031) THEN
            SD_VF(JROF,YSD_VF%YBCBF%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210032) THEN
            SD_VF(JROF,YSD_VF%YBCFF%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210033) THEN
            SD_VF(JROF,YSD_VF%YOMBF%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210034) THEN
            SD_VF(JROF,YSD_VF%YOMFF%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210035) THEN
            SD_VF(JROF,YSD_VF%YSO2L%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210036) THEN
            SD_VF(JROF,YSD_VF%YSO2H%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210037) THEN
            SD_VF(JROF,YSD_VF%YVOLC%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210038) THEN
            SD_VF(JROF,YSD_VF%YVOLE%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210039) THEN
            SD_VF(JROF,YSD_VF%YSOA%MP,IBL)   =ZTS
          ELSEIF (JGRIBC == 210040) THEN
            SD_VF(JROF,YSD_VF%YBCGF%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210041) THEN
            SD_VF(JROF,YSD_VF%YOMGF%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210042) THEN
            SD_VF(JROF,YSD_VF%YSOGF%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210043) THEN
            SD_VF(JROF,YSD_VF%YDMSO%MP,IBL)  =ZTS
          ENDIF
        ENDDO
      ENDIF
    ENDDO

    DO JGRIBC=210052,210054
      IPARMAL=-1
      DO JCL=1,ICLIM
        IF (NCLIGC(JCL) == JGRIBC) THEN
          IPARMAL=JCL
          EXIT
        ENDIF
      ENDDO
      IF(IPARMAL > 0) THEN
        DO JROF =1,IEND
          IF (LMCCIEC) THEN
            ZTS=CLIMR(JSTGLO+JROF-1,NP1,IPARMAL)*ZPOID1 &
             & +CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)*ZPOID2  
          ELSE
            ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPARMAL)
          ENDIF
          IF     (JGRIBC == 210052) THEN
            SD_VF(JROF,YSD_VF%YAERDEP%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210053) THEN
            SD_VF(JROF,YSD_VF%YAERLTS%MP,IBL)  =ZTS
          ELSEIF (JGRIBC == 210054) THEN
            SD_VF(JROF,YSD_VF%YAERSCC%MP,IBL)  =ZTS
          ENDIF
        ENDDO
      ENDIF
    ENDDO

  ENDIF

! For NEMO single executable coupling updates to ocean fields are now
! done in updnemoocean.F90
  IF (.NOT.LNEMOCOUP) THEN  
! Fill arrays, ensuring compatibility of ice T, ice cover, SST and
!    surface T 
    DO JCL=1,ICLIM
      IF (NCLIGC(JCL) == 139) EXIT
    ENDDO
    IPAR139=JCL
    DO JCL=1,ICLIM
      IF (NCLIGC(JCL) == 31) EXIT
    ENDDO
    IPAR31=JCL
    ZR2D = 180.0_JPRB / RPI

    DO JROF =1,IEND
      IF(SD_VF(JROF,YSD_VF%YLSM%MP,IBL) <= 0.5_JPRB)THEN
!  No monthly interpolation of SST possible from OASIS
        IF (LMCCIEC .AND. (.NOT.LMCC04) .AND. .NOT.LEOCML) THEN
          ZTS=CLIMR(JSTGLO+JROF-1,NP1,IPAR139)*ZPOID1 &
           & +CLIMR(JSTGLO+JROF-1,NP2,IPAR139)*ZPOID2  
          ZCI=CLIMR(JSTGLO+JROF-1,NP1,IPAR31)*ZPOID1 &
           & +CLIMR(JSTGLO+JROF-1,NP2,IPAR31)*ZPOID2  
        ELSEIF(LEOCML) THEN
          ZLAT1 = RNORTHML - 10.0_JPRB
          ZLAT2 = RSOUTHML + 10.0_JPRB

          IF ( REASTML - RWESTML < 360.0_JPRB ) THEN
             ZLON1 = REASTML - 10.0_JPRB
             ZLON2 = RWESTML + 10.0_JPRB
          ELSE
             ZLON1 = REASTML
             ZLON2 = RWESTML
          ENDIF

          ZLON = YRGSGEOM_NB%GELAM(JSTGLO+JROF-1)*ZR2D 
          IF ( RWESTML < 0 .AND. ZLON > 180.0_JPRB ) THEN
              ZLON = YRGSGEOM_NB%GELAM(JSTGLO+JROF-1)*ZR2D - 360.0_JPRB
          ENDIF
          ZLAT = YRGSGEOM_NB%GELAT(JSTGLO+JROF-1)*ZR2D 


          IF( ZLAT <= ZLAT1 .AND. ZLAT >= ZLAT2 .AND. ZLON <= ZLON1 .AND. ZLON >= ZLON2  ) THEN 
            IF (.NOT.INVML) THEN
                ZTS=SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT  ! degC -> K
                ZSTL=SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT
            ELSE
                ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
                IF (ZTS == 19591204.0_JPRB)THEN
                  ZTS=SP_RR(JROF,YSP_RR%YT%MP,IBL)
                ENDIF
                ZSTL=ZTS
                SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) = ZTS - RTT
            ENDIF
          ELSEIF ( ZLAT >ZLAT1 .AND. ZLAT <=  RNORTHML .AND. ZLON <= ZLON1 .AND. ZLON >= ZLON2 ) THEN
            ZW = (RNORTHML - ZLAT) / 10.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                      & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                     & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
             ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                      & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL= (1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                     & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
             ENDIF
          ELSEIF(  ZLAT >= RSOUTHML .AND. ZLAT < ZLAT2 .AND. ZLON <= ZLON1 .AND. ZLON >= ZLON2 ) THEN
            ZW = (ZLAT-RSOUTHML) / 10.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=(1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ENDIF
          ELSEIF( ZLON >= RWESTML .AND. ZLON < ZLON2 .AND. ZLAT <= ZLAT1 .AND. ZLAT >= ZLAT2 ) THEN
            ZW = (ZLON-RWESTML) / 10.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                  & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                  & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                  & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL= (1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                  & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ENDIF
          ELSEIF( ZLON > ZLON1 .AND. ZLON <= REASTML .AND. ZLAT <= ZLAT1 .AND. ZLAT >= ZLAT2 ) THEN
            ZW = (REASTML-ZLON) / 10.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL= (1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ENDIF
          ELSEIF( ZLON > ZLON1 .AND. ZLON <= REASTML .AND. ZLAT > ZLAT1 .AND. ZLAT <= RNORTHML ) THEN
            ZW = (REASTML-ZLON)*(RNORTHML-ZLAT) / 100.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=(1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ENDIF
          ELSEIF( ZLON > ZLON1 .AND. ZLON <= REASTML .AND. ZLAT < ZLAT2 .AND. ZLAT >= RSOUTHML ) THEN
            ZW = (REASTML-ZLON)*(ZLAT-RSOUTHML) / 100.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=(1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ENDIF
          ELSEIF( ZLON < ZLON2 .AND. ZLON >= RWESTML .AND. ZLAT < ZLAT2 .AND. ZLAT >= RSOUTHML ) THEN
            ZW = (ZLON-RWESTML)*(ZLAT-RSOUTHML) / 100.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=(1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ENDIF
          ELSEIF( ZLON < ZLON2 .AND. ZLON >= RWESTML .AND. ZLAT > ZLAT1 .AND. ZLAT <= RNORTHML ) THEN
            ZW = (ZLON-RWESTML)*(RNORTHML-ZLAT) / 100.0_JPRB
            IF (.NOT.INVML) THEN
               ZTS = ZW * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL=ZW * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + (1.0_JPRB-ZW) * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ELSE
               ZTS = (1.0_JPRB-ZW) * ( SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               ZSTL= (1.0_JPRB-ZW) * ( SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT ) &
                   & + ZW * CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
            ENDIF
          ELSE
            IF (.NOT.INVML) THEN
              ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
               IF (ZTS == 19591204.0_JPRB)THEN
                 ZTS=SP_RR(JROF,YSP_RR%YT%MP,IBL)
               ENDIF
               ZSTL=ZTS
               SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) = ZTS - RTT
            ELSE
                ZTS=SP_OM(JROF,1,YSP_OM%YTO%MP,IBL) + RTT  ! degC -> K
                ZSTL=SP_OM(JROF,14,YSP_OM%YTO%MP,IBL) + RTT
            ENDIF
          ENDIF  
          ZCI=CLIMR(JSTGLO+JROF-1,NP2,IPAR31)
        ELSE
          ZTS=CLIMR(JSTGLO+JROF-1,NP2,IPAR139)
          ZCI=CLIMR(JSTGLO+JROF-1,NP2,IPAR31)
        ENDIF
!    DEFINE LOGICALS FOR OLD AND NEW SEA-ICE
        LLICEO(JROF)=SD_VF(JROF,YSD_VF%YCI%MP,IBL) > ZRCIMIN
        LLICEN(JROF)=ZCI > ZRCIMIN
        IF (LLICEN(JROF)) THEN
          SD_VF(JROF,YSD_VF%YCI%MP,IBL)=ZCI
        ELSE
          SD_VF(JROF,YSD_VF%YCI%MP,IBL)=0.
        ENDIF
        IF (LLICEN(JROF).AND.LLICEO(JROF)) THEN
! SEA-ICE TO SEA-ICE
          SD_VF(JROF,YSD_VF%YSST%MP,IBL)     =ZRTFREEZSICE
          SP_SB(JROF,1,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,1,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_SB(JROF,2,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,2,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_SB(JROF,3,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,3,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_SB(JROF,4,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,4,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_RR(JROF,YSP_RR%YT%MP,IBL)    =SP_SB(JROF,1,YSP_SB%YT%MP,IBL)
        ELSEIF (LLICEN(JROF).AND..NOT.LLICEO(JROF)) THEN
! SEA TO SEA-ICE
          SD_VF(JROF,YSD_VF%YSST%MP,IBL)      =ZRTFREEZSICE
          SP_SB(JROF,1,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
          SP_SB(JROF,2,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
          SP_SB(JROF,3,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
          SP_SB(JROF,4,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
          SP_SB(JROF,1,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,1,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_SB(JROF,2,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,2,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_SB(JROF,3,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,3,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_SB(JROF,4,YSP_SB%YT%MP,IBL)=SD_VF(JROF,YSD_VF%YCI%MP,IBL)*SP_SB(JROF,4,YSP_SB%YTL%MP,IBL)+ &
           & (1.-SD_VF(JROF,YSD_VF%YCI%MP,IBL))*SD_VF(JROF,YSD_VF%YSST%MP,IBL)  
          SP_RR(JROF,YSP_RR%YT%MP,IBL)    =SP_SB(JROF,1,YSP_SB%YT%MP,IBL)
        ELSE
!    SEA TO SEA OR SEA-ICE TO SEA
!       increase SKIN with same amount as SST
          IF (LEOCWA .OR. LEOCCO) THEN
            ZDSST0=ZTS-SD_VF(JROF,YSD_VF%YSST%MP,IBL)
          ELSE 
            ZDSST0=0.
          ENDIF
          IF (ZTS == 19591204.0_JPRB)THEN
            ZDSST0=0.
            ZTS=SP_RR(JROF,YSP_RR%YT%MP,IBL)
          ENDIF
          SD_VF(JROF,YSD_VF%YSST%MP,IBL)     =ZTS
          SP_RR(JROF,YSP_RR%YT%MP,IBL)    =SP_RR(JROF,YSP_RR%YT%MP,IBL)+ZDSST0
          IF(LEOCML) THEN ! For KPP in VAREPS
            SP_SB(JROF,1,YSP_SB%YT%MP,IBL)=ZSTL
            SP_SB(JROF,2,YSP_SB%YT%MP,IBL)=ZSTL
            SP_SB(JROF,3,YSP_SB%YT%MP,IBL)=ZSTL
            SP_SB(JROF,4,YSP_SB%YT%MP,IBL)=ZSTL
          ELSE
            SP_SB(JROF,1,YSP_SB%YT%MP,IBL)=ZTS
            SP_SB(JROF,2,YSP_SB%YT%MP,IBL)=ZTS
            SP_SB(JROF,3,YSP_SB%YT%MP,IBL)=ZTS
            SP_SB(JROF,4,YSP_SB%YT%MP,IBL)=ZTS
          ENDIF
          SP_SB(JROF,1,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
          SP_SB(JROF,2,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
          SP_SB(JROF,3,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
          SP_SB(JROF,4,YSP_SB%YTL%MP,IBL)=ZRTFREEZSICE
        ENDIF
      ENDIF
    ENDDO
    IF (LECURR .AND. LMCC04) THEN
      DO JCL=1,ICLIM
        IF (NCLIGC(JCL) == 131) EXIT
      ENDDO
      IPAR131=JCL
      DO JCL=1,ICLIM
        IF (NCLIGC(JCL) == 132) EXIT
      ENDDO
      IPAR132=JCL
      DO JROF =1,IEND
        IF((SD_VF(JROF,YSD_VF%YLSM%MP,IBL) <= 0.5_JPRB).AND..NOT.LLICEN(JROF))THEN
          ZCU=CLIMR(JSTGLO+JROF-1,NP2,IPAR131)
          SD_VF(JROF,YSD_VF%YUCUR%MP,IBL)    =ZCU
          ZCV=CLIMR(JSTGLO+JROF-1,NP2,IPAR132)
          SD_VF(JROF,YSD_VF%YVCUR%MP,IBL)    =ZCV
        ELSE
          SD_VF(JROF,YSD_VF%YUCUR%MP,IBL)=0.0_JPRB
          SD_VF(JROF,YSD_VF%YVCUR%MP,IBL)=0.0_JPRB
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDDO

LLFIRST=.FALSE.

WRITE(NULOUT,*) 'UPDCLIE finished'
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UPDCLIE',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE UPDCLIE

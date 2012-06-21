SUBROUTINE SUEDIM(KSEFRE,KSPECG)

!**** *SUEDIM * - Setting up of the dimensioning of the Aladin model

!     Purpose.
!     --------
!           Initialization of YEMDIM, and some prints
!**   Interface.
!     ----------
!        *CALL* *SUEDIM*

!        Explicit arguments :
!        --------------------

!          KSEFRE : number of degrees of freedom in the spectral space
!          KSPECG : number of complex spectral coefficients

!        Implicit arguments :
!        --------------------
!           Module YEMDIM

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-24
!        V.Ducrocq (92-07-06) for coupling variables.
!        A.Joly (29-9-92) nouveau couplage
!        R.Bubnova (04-02-95) NH variables and cleaning
!        Modified : 95-05-30  F90
!        J.Boutahar:95-12-14 FOR FULLPOS OF ALADIN
!        R. EL Khatib : 96-05-13 NDGLSUR for "under-linear" grid
!        R. EL Khatib : 98-02-04 remove NFGPNH already in SUDIM
!        Ryad El Khatib  00-12-20: Remove erroneous prints after reading command line
!        R. El Khatib : 01-12-06 Cleaning sm variables
!        C.Moussy    : 03-10-06 Cleaning NG?D? variables after introduction gfl structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 04-08-05 Call ELLIPS and save limits in YEMDIM
!        R. Brozkova  : 05-07-19 Coupling of "X" part of divergence (NH)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG     ,NDLON    ,NDGUXG    ,NDLUXG    ,&
 & NFLEVG   ,NFTHER   ,NF3D     ,LUVDER   ,&
 & NMSMAX   ,NSMAX    ,NSAUX    ,LVOR     ,&
 & LADER  
USE PERDIM   , ONLY : JPN1SP
USE YEMDIM   , ONLY : NS3DFD   ,NS2DFD   ,NS3DFI   ,NS2DFI   ,&
 & NS3DYX   ,NS2DYX  ,NFTM     ,NDGLSUR  ,NSECPL   ,NISMAX   ,&
 & NSECPLG  ,NBZONG  ,NBZONL   ,NGALFU   ,NGALEF   ,NISNAX   ,&
 & NEDOM    ,LECOBI  ,NAS1B    ,NAS1E  
USE YOMCT0   , ONLY : LNHDYN   ,LFPART2  ,LALLOPR
USE YEMCT0   , ONLY : NBICOU   ,NBICOT   ,NBICOQ   ,NBICOP   ,&
 & NBICPD   ,NBICVD   ,NBICNHX ,NECRIPL  
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMARG   , ONLY : NULIM    ,NARGS
USE YOMDYNA  , ONLY : NVDVAR   ,LGWADV

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(OUT) :: KSEFRE
INTEGER(KIND=JPIM), INTENT(OUT) :: KSPECG

INTEGER(KIND=JPIM) :: IAL1, IAL2, IDGLSUR, IDGSUR1, JA, JM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=35) :: CLFMT='(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)'

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "nemdim.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDIM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES AND MODIFY THEM.
!           -----------------------------------

!*       1.1 SET DEFAULT VALUES.

IF (NARGS /= 0.OR.LFPART2) THEN
  NBZONL=NULIM(7)
  NBZONG=NULIM(8)
  NEDOM=NULIM(2) 
ELSE
  NBZONG=8
  NBZONL=8
  NEDOM  = 1
ENDIF
NGALEF = 0

! * calculation of NGALFU (for variables U,ln(prehyds),
!   thermodynamic variables, and "q").
!   Last +1 is for GFL variables that are all coupled as Q variable.
NGALFU = 2 + NFTHER + 1

!*       1.2 READ NAMELIST.

CALL POSNAM(NULNAM,'NEMDIM')
READ(NULNAM,NEMDIM)

!*        1.3 MODIFY DEFAULT VALUES WITH COMMAND LINE

IF (NARGS /= 0.OR.LFPART2) THEN
  IF (NBZONL /= NULIM(7)) THEN
    NBZONL=NULIM(7)
    WRITE(NULERR,*) 'NBZONL OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NBZONG /= NULIM(8)) THEN
    NBZONG=NULIM(8)
    WRITE(NULERR,*) 'NBZONG OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NEDOM /= NULIM(2)) THEN
    NEDOM=NULIM(2)
    WRITE(NULERR,*) 'NEDOM OVERWRITTEN BY COMMAND LINE'
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2. Initialize dimensioning.
!           ------------------------

NS3DFD =NF3D+NSAUX
NS2DFD =1
NS3DFI =2*NF3D
NS2DFI =2*NS2DFD
NS3DYX =2*NF3D
NS2DYX =2*NS2DFD
NFTM   =2*NMSMAX+2
IDGLSUR=MAX(NDGLG,2*NSMAX+1)
IDGSUR1=3-MOD(IDGLSUR,2)
NDGLSUR=IDGLSUR+IDGSUR1

ALLOCATE(NISMAX(0:NSMAX))
IF (LALLOPR) WRITE(NULOUT,CLFMT) 'NISMAX   ',SIZE(NISMAX ),SHAPE(NISMAX )
ALLOCATE(NISNAX(0:NMSMAX))
IF (LALLOPR) WRITE(NULOUT,CLFMT) 'NISNAX   ',SIZE(NISNAX ),SHAPE(NISNAX )

IF (NARGS /= 0.OR.LFPART2) THEN
! Let's call ellips here, but it should rather be guessed by the input file !
  CALL ELLIPS(NSMAX,NMSMAX,NISNAX,NISMAX)
ELSE
  CALL ELLIPS(NSMAX,NMSMAX,NISNAX,NISMAX)
ENDIF

KSEFRE=0
DO JM=0,NMSMAX
  KSEFRE=KSEFRE+4*(NISNAX(JM)+1)
ENDDO
KSPECG  = KSEFRE/2
NSECPL  = KSEFRE/4
NSECPLG=  NSECPL

IF((NBZONL /= 0).OR.(NBZONG /= 0).OR.(NDLUXG /= NDLON).OR.&
   & (NDGUXG /= NDGLG)) THEN  
  LECOBI=.TRUE.
ELSE
  LECOBI=.FALSE.
ENDIF

!     dimensioning related to coupling
!     number of different coupling function alpha

IF ( LECOBI ) THEN

  IF ( NBICOU == 1.OR. NBICOT == 1.OR. NBICOQ == 1 &
     & .OR. NBICOP == 1.OR. NBICPD == 1.OR. NBICVD == 1 ) THEN  
    NGALEF = 1
  ENDIF
  IF ( NBICOU == 2 ) NGALEF = NGALEF + 1
  IF ( NBICOT == 2 ) NGALEF = NGALEF + 1
  IF ( NBICOQ == 2 ) NGALEF = NGALEF + 1
  IF ( NBICOP == 2 ) NGALEF = NGALEF + 1

  IF (LNHDYN) THEN
    IF ( NBICPD == 2 ) NGALEF = NGALEF + 1
    IF ( NBICVD == 2 ) NGALEF = NGALEF + 1
    IF(NVDVAR == 4  .AND. .NOT.LGWADV) THEN
      IF ( NBICNHX == 2 ) NGALEF = NGALEF + 1
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3. Check for aliasing
!           ------------------

IAL1=3*NSMAX+1-NDGLG
IAL2=3*NMSMAX+1-NDLON
IF(IAL1 > 0.OR.IAL2 > 0) THEN
  WRITE(UNIT=NULOUT,FMT='('' ******** ALIASING IN THE ''&
   & ,'' ALADIN ********** '')')  
ENDIF

!     ------------------------------------------------------------------

!*       4. Prints
!           ------

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' == SUEDIM == '
WRITE(NULOUT,'('' DIMENSIONING OF ALADIN'')')
WRITE(NULOUT,'('' NMSMAX ='',I6,&
 & '' NS3DFD='',I6,'' NS2DFD  ='',I6,&
 & '' NS3DFI='',I6,'' NS2DFI  ='',I6,&
 & '' NS3DYX='',I6,'' NS2DYX  ='',I6,&
 & '' NFTM  ='',I6,'' NDGLSUR= '',I6,&
 & '' NSECPL='',I6,'' NSECPLG='',I6)')&
 & NMSMAX ,NS3DFD,NS2DFD,NS3DFI,NS2DFI,NS3DYX,NS2DYX,&
 & NFTM,NDGLSUR,NSECPL,NSECPLG  
WRITE(NULOUT,'('' NBZONG ='',I6,'' NBZONL ='',I6)')NBZONG,NBZONL
WRITE(UNIT=NULOUT,FMT=' (''LECOBI = '',L2)') LECOBI
WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' NGALFU = ',NGALFU,' NGALEF = ',NGALEF
IF (NECRIPL /= 0.AND.( NBICOU /= NBICOT.OR.NBICOU /= NBICOP ) ) THEN
  WRITE(NULOUT,*) 'T1 COUPL. DOESNT LET COUPL. FUNCTIONS DIFFER'
  CALL ABOR1 ('SUEDIM: ABOR1 CALLED')
ENDIF
WRITE(NULOUT,*) ' Control Vorticity divergence wind derivativesjjj '
WRITE(NULOUT,*) ' NFTHER = ',NFTHER
WRITE(NULOUT,*) ' LVOR = ',LVOR,' LADER = ',LADER, ' LUVDER = ',LUVDER
WRITE(NULOUT,*) ' '

!     ------------------------------------------------------------------

!*       5. Positionning (for SPA1)
!           -----------------------

DO JA=0,JPN1SP
  NAS1B(JA)=-999
  NAS1E(JA)=-999
ENDDO

NAS1B(0)=1
NAS1E(0)=NFLEVG*2
NAS1B(1)=1
NAS1E(1)=NFLEVG
NAS1B(2)=NAS1B(1)+NAS1E(1)
NAS1E(2)=NFLEVG

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUEDIM

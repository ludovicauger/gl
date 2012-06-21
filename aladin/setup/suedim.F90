SUBROUTINE SUEDIM

!**** *SUEDIM * - Setting up of the dimensioning of the Aladin model

!     Purpose.
!     --------
!           Initialization of YEMDIM, and some prints
!**   Interface.
!     ----------
!        *CALL* *SUEDIM*

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------
!           Common YEMDIM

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
!    R. El Khatib : 01-12-06 Cleaning sm variables
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG     ,NDLON    ,NDGUXG    ,NDLUXG    ,&
            &NFLEVG   ,NFTHER   ,NFPASS   ,NF3D     ,LUVDER   ,&
            &NMSMAX   ,NSMAX    ,NSEFRE   ,NSAUX    ,LVOR     ,&
            &LGRAQ    ,LADER
USE PERDIM   , ONLY : JPN1SP
USE YEMDIM   , ONLY : NS3DFD   ,NS2DFD   ,NS3DFI   ,NS2DFI   ,&
            &NS3DYX   ,NS2DYX   ,NFTM     ,NDGLSUR  ,NSECPL   ,&
            &NSECPLG  ,NBZONG   ,NBZONL   ,NG3D3    ,NG2D3    ,&
            &NGALFU   ,NGALEF   ,NEDOM    ,LECOBI   ,NAS1B    ,&
            &NAS1E
USE YOMCT0   , ONLY : LNHDYN   ,LFPART2
USE YEMCT0   , ONLY : NBICOU   ,NBICOT   ,NBICOQ   ,NBICOP   ,&
            &NBICPD   ,NBICVD   ,NECRIPL
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMARG   , ONLY : NULIM    ,NARGS


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IAL1, IAL2, IDGLSUR, IDGSUR1, IFTHER, JA


#include "nemdim.h"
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
NGALFU = 1 + NFTHER + NFPASS + 1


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

NSECPL=NSEFRE/4
NSECPLG=NSECPL

NG3D3 = 0
NG2D3 = 0
IFTHER= 0

IF((NBZONL /= 0).OR.(NBZONG /= 0).OR.(NDLUXG /= NDLON).OR.&
  &(NDGUXG /= NDGLG)) THEN
  LECOBI=.TRUE.
ELSE
  LECOBI=.FALSE.
ENDIF

!     dimensioning related to coupling

IF ( LECOBI ) THEN

  IF ( NBICOU == 1.OR. NBICOT == 1.OR. NBICOQ == 1 &
   &.OR. NBICOP == 1.OR. NBICPD == 1.OR. NBICVD == 1 ) THEN
    NGALEF = 1
  ENDIF
  IF ( NBICOU == 2 ) NGALEF = NGALEF + 1
  IF ( NBICOT == 2 ) NGALEF = NGALEF + 1
  IF ( NBICOQ == 2 ) NGALEF = NGALEF + 1
  IF ( NBICOP == 2 ) NGALEF = NGALEF + 1

  IF (LNHDYN) THEN
    IF ( NBICPD == 2 ) NGALEF = NGALEF + 1
    IF ( NBICVD == 2 ) NGALEF = NGALEF + 1
  ENDIF

!       counting fields to be stored in GT3 files or arrays
  NG3D3 = 2 + NFTHER + NFPASS
  NG2D3 = 1
  IF ( NG3D3+NG2D3  >  NGALFU+1 ) THEN
    WRITE (NULOUT,*) ' *** ERROR SUEDIM *** NUMBER OF ',&
     &'DIFFERENT COUPLING VARIABLES UNDERESTIMATED '
    WRITE (NULOUT,*) ' NGALFU = ',NGALFU
    WRITE (NULOUT,*) ' NFTHER = ',NFTHER,' NFPASS = ',NFPASS
  ENDIF

  IF ( LVOR.AND.LADER ) THEN
!     Vorticity
    NG3D3 = NG3D3 + 1
  ENDIF
  IF ( LADER ) THEN
!     Divergence
    NG3D3 = NG3D3 + 1
!     Derivatives, passive scalars
    NG3D3 = NG3D3 + 2*NFPASS
!     Derivatives, surface pressure
    NG2D3 = NG2D3 + 2

    IF ( LGRAQ ) THEN
      IFTHER = NFTHER
    ELSE
      IFTHER = MIN(1,NFTHER)
    ENDIF
!     Derivatives, thermodynamic variables
    NG3D3 = NG3D3 + 2*IFTHER
  ENDIF
  IF ( LUVDER ) THEN
!     Wind derivatives
    NG3D3 = NG3D3 + 2
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3. Check for aliasing
!           ------------------


IAL1=3*NSMAX+1-NDGLG
IAL2=3*NMSMAX+1-NDLON
IF(IAL1 > 0.OR.IAL2 > 0) THEN
  WRITE(UNIT=NULOUT,FMT='('' ******** ALIASING IN THE ''&
   &,'' ALADIN ********** '')')
ENDIF

!*       4. Prints
!           ------


WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' == SUEDIM == '
WRITE(NULOUT,'('' DIMENSIONING OF ALADIN'')')
WRITE(NULOUT,'('' NMSMAX ='',I6,&
               &'' NS3DFD='',I6,'' NS2DFD  ='',I6,&
               &'' NS3DFI='',I6,'' NS2DFI  ='',I6,&
               &'' NS3DYX='',I6,'' NS2DYX  ='',I6,&
               &'' NFTM  ='',I6,'' NDGLSUR= '',I6,&
               &'' NSECPL='',I6,'' NSEFRE = '',I6,&
               &'' NSECPLG='',I6)')&
 &NMSMAX ,NS3DFD,NS2DFD,NS3DFI,NS2DFI,NS3DYX,NS2DYX,&
             &NFTM,NDGLSUR,NSECPL,NSEFRE,NSECPLG
WRITE(NULOUT,'('' NBZONG ='',I6,'' NBZONL ='',I6)')NBZONG,NBZONL
WRITE(UNIT=NULOUT,FMT=' (''LECOBI = '',L2)') LECOBI
WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' NGALFU = ',NGALFU,' NGALEF = ',NGALEF
IF (NECRIPL /= 0.AND.( NBICOU /= NBICOT.OR.NBICOU /= NBICOP ) ) THEN
  WRITE(NULOUT,*) 'T1 COUPL. DOESNT LET COUPL. FUNCTIONS DIFFER'
  CALL ABOR1 ('SUEDIM: ABOR1 CALLED')
ENDIF
WRITE(NULOUT,*) ' Recalling ingredients for sizing GT3 '
WRITE(NULOUT,*) ' NFTHER = ',NFTHER,' NFPASS = ',NFPASS,' IFTHER = ',IFTHER
WRITE(NULOUT,*) ' LVOR = ',LVOR,' LADER = ',LADER,&
  &' LGRAQ = ',LGRAQ,' LUVDER = ',LUVDER
WRITE(NULOUT,*) ' NG3D3 = ',NG3D3,' NG2D3 = ',NG2D3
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

RETURN
END SUBROUTINE SUEDIM

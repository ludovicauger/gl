SUBROUTINE SUALGES

!      SUALGES - Allocate arrays used in computation of first guess constraint.

!     Purpose: Allocate background-related arrays for Jb and for Canari OI.
!     -------

!     Interface: called from SU0YOMB
!     ---------

!     Author: BILL HECKLEY 90-07-04
!     ------

!     Modifications:
!     -------------
!     PATRICK MOLL  LE 28/01/91
!     BILL HECKLEY      3/06/91  - VERTICAL CORRELATIONS
!     BILL HECKLEY     19/02/92  - Introduce mass field P and
!                                  eigenvectors of vertical correlations
!     BILL HECKLEY     17/03/93  - Arrays for defining error correlations
!     Erik Andersson   06/07/93  - Non-separable structure functions
!     L Isaksen        05/05/96  - Adapted for Message Passing
!     John Derber      96/07/05  - implement statistical balance arrays
!     John Derber      96/08/27  - implement (T,ps) covariances
!     Elias Holm       97/10/29  - include ozone
!     F. Taillefer     97/10/09  - add 1D-hor array for sigma guess in CANARI
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMGEM   , ONLY : NGPTOT
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LSIMOB
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSPEC2   ,NCMAX,LSPO3
USE YOMDIMO  , ONLY : NOBTOT
USE YOMJG    , ONLY : LJBENER  ,L_JBVCOORD ,SIBI     ,&
            &FP2TPS   ,FGSCNM  ,FGEDVNS  ,FGEGVNS  ,&
            &FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,FGEDVNQ  ,&
            &FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3 ,EPSBALM  ,EPSBALW  ,&
            &FCEMN    ,FCEIMN   ,FGMWNE   ,STPS     ,&
            &SDIV     ,SO3      ,BFACT1   ,BFACT2   ,NOFCEF
USE YOMJGPV  , ONLY : dmat,qmat,qumat,o3mat,oumat,lbalpv
USE YOMFCEB  , ONLY : NFCEBVO   ,NFCEBD   ,NFCEBQ   ,NFCEBTU   ,&
            &NFCEBSPU ,NFCEBO3  ,NFCEBZ   ,FCEBUF   ,GPBUF_JBVCOORD
USE QASSET   , ONLY : ESIG
USE GRIDPOINT_BUFFERS , ONLY : ALLOCATE_GRIDPOINT_BUFFER


IMPLICIT NONE


!     ------------------------------------------------------------------
!     1. Allocate arrays for variational background constraint Jb
!        --------------------------------------------------------

IF( (ABS(NCONF)/100 == 1.AND..NOT.LSIMOB).OR.NCONF/100 == 6&
&                                        .OR.NCONF/100 == 8 )  THEN

!         1.1 Inverse of diagonal horizontal correlation spectrum

  ALLOCATE (FGSCNM%VOR(NFLEVG,0:NCMAX))
  WRITE(NULOUT,9990) 'FGSCNM%VOR',SIZE(FGSCNM%VOR),SHAPE(FGSCNM%VOR)

  ALLOCATE (FGSCNM%DIV(NFLEVG,0:NCMAX))
  WRITE(NULOUT,9990) 'FGSCNM%DIV',SIZE(FGSCNM%DIV),SHAPE(FGSCNM%DIV)

  ALLOCATE (FGSCNM%TU (NFLEVG,0:NCMAX))
  WRITE(NULOUT,9990) 'FGSCNM%TU ',SIZE(FGSCNM%TU ),SHAPE(FGSCNM%TU )

  ALLOCATE (FGSCNM%Q  (NFLEVG,0:NCMAX))
  WRITE(NULOUT,9990) 'FGSCNM%Q  ',SIZE(FGSCNM%Q  ),SHAPE(FGSCNM%Q  )

  ALLOCATE (FGSCNM%PSU(0:NCMAX))
  WRITE(NULOUT,9990) 'FGSCNM%PSU',SIZE(FGSCNM%PSU),SHAPE(FGSCNM%PSU)

  IF (LSPO3) THEN
    ALLOCATE(FGSCNM%O3(NFLEVG,0:NCMAX))
    WRITE(NULOUT,9990) 'FGSCNM%O3 ',SIZE(FGSCNM%O3),SHAPE(FGSCNM%O3)
  ENDIF

!         1.2 Inverse square root of non-separable vertical error correls
!             Vorticity, unbalanced mass, divergence, specific humidity.

  ALLOCATE(FGEDVNS(NFLEVG,NFLEVG,0:NSMAX))
  ALLOCATE(FGEGVNS(NFLEVG,0:NSMAX))
  ALLOCATE(FGEDVND(NFLEVG,NFLEVG,0:NSMAX))
  ALLOCATE(FGEGVND(NFLEVG,0:NSMAX))
  ALLOCATE(FGEDVNQ(NFLEVG,NFLEVG,0:NSMAX))
  ALLOCATE(FGEGVNQ(NFLEVG,0:NSMAX))
  WRITE(NULOUT,9990) 'FGEDVNS  ',SIZE(FGEDVNS ),SHAPE(FGEDVNS )
  WRITE(NULOUT,9990) 'FGEGVNS  ',SIZE(FGEGVNS ),SHAPE(FGEGVNS )
  WRITE(NULOUT,9990) 'FGEDVND  ',SIZE(FGEDVND ),SHAPE(FGEDVND )
  WRITE(NULOUT,9990) 'FGEGVND  ',SIZE(FGEGVND ),SHAPE(FGEGVND )
  WRITE(NULOUT,9990) 'FGEDVNQ  ',SIZE(FGEDVNQ ),SHAPE(FGEDVNQ )
  WRITE(NULOUT,9990) 'FGEGVNQ  ',SIZE(FGEGVNQ ),SHAPE(FGEGVNQ )
  ALLOCATE(FGEDVNU(NFLEVG+1,NFLEVG+1,0:NSMAX))
  ALLOCATE(FGEGVNU(NFLEVG+1,0:NSMAX))
  WRITE(NULOUT,9990) 'FGEDVNU  ',SIZE(FGEDVNU ),SHAPE(FGEDVNU )
  WRITE(NULOUT,9990) 'FGEGVNU  ',SIZE(FGEGVNU ),SHAPE(FGEGVNU )
  IF (LSPO3) THEN
    ALLOCATE(FGEDVNO3(NFLEVG,NFLEVG,0:NSMAX))
    ALLOCATE(FGEGVNO3(NFLEVG,0:NSMAX))
    WRITE(NULOUT,9990) 'FGEDVNO3 ',SIZE(FGEDVNO3),SHAPE(FGEDVNO3)
    WRITE(NULOUT,9990) 'FGEGVNO3 ',SIZE(FGEGVNO3),SHAPE(FGEGVNO3)
  ENDIF


!         1.3 Definition of the standard errors

  ALLOCATE(FCEMN%VO(NFLEVG))
  ALLOCATE(FCEMN%U (NFLEVG))
  ALLOCATE(FCEMN%Z (NFLEVG))
  ALLOCATE(FCEMN%Q (NFLEVG))
  ALLOCATE(FCEMN%T (NFLEVG))
  ALLOCATE(FCEMN%TU(NFLEVG))
  ALLOCATE(FCEMN%D (NFLEVG))
  IF (LSPO3) THEN
    ALLOCATE(FCEMN%O3(NFLEVG))
  ENDIF

  ALLOCATE(FCEIMN(NOFCEF))
  WRITE(NULOUT,9990) 'FCEIMN   ',SIZE(FCEIMN),SHAPE(FCEIMN)

NFCEBVO   = 0
NFCEBD    = NFLEVG
NFCEBQ    = NFLEVG*2
NFCEBTU   = NFLEVG*3
NFCEBSPU  = NFLEVG*4
IF (LSPO3) THEN
  NFCEBO3 = NFLEVG*4+1
ELSE
  NFCEBO3 = HUGE(1)
ENDIF
NFCEBZ    = HUGE(1)

CALL ALLOCATE_GRIDPOINT_BUFFER ('FCEBUF',FCEBUF,NOFCEF,1)

!         Jb vertical levels

IF (L_JBVCOORD) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GPBUF_JBVCOORD',GPBUF_JBVCOORD,2*NFLEVG,1)
ENDIF

  ALLOCATE(FGMWNE(NGPTOT))
  WRITE(NULOUT,9990) 'FGMWNE   ',SIZE(FGMWNE),SHAPE(FGMWNE)

!         1.4 Definition of the balance constraint

  if (lbalpv) then
    ALLOCATE(dmat(NFLEVG,0:NSMAX))
    ALLOCATE(qmat(NFLEVG,0:NSMAX))
    ALLOCATE(qumat(NFLEVG,0:NSMAX))
    WRITE(NULOUT,9990) 'dmat     ',SIZE(dmat)  ,SHAPE(dmat)
    WRITE(NULOUT,9990) 'qmat     ',SIZE(qmat)  ,SHAPE(qmat)
    WRITE(NULOUT,9990) 'qumat    ',SIZE(qumat)  ,SHAPE(qumat)
    IF (LSPO3) THEN 
      ALLOCATE(o3mat(NFLEVG,0:NSMAX))
      ALLOCATE(oumat(NFLEVG,0:NSMAX))
      WRITE(NULOUT,9990) 'o3mat     ',SIZE(o3mat)  ,SHAPE(o3mat)
      WRITE(NULOUT,9990) 'oumat    ',SIZE(oumat)  ,SHAPE(oumat)
    ENDIF
  else
    ALLOCATE(STPS(NFLEVG+1,2*NFLEVG,0:NSMAX))
    ALLOCATE(SDIV(NFLEVG,NFLEVG,0:NSMAX))
    WRITE(NULOUT,9990) 'STPS     ',SIZE(STPS)  ,SHAPE(STPS)
    WRITE(NULOUT,9990) 'SDIV     ',SIZE(SDIV)  ,SHAPE(SDIV)
    IF (LSPO3) THEN
      ALLOCATE(SO3(NFLEVG,NFLEVG,0:NSMAX))
      WRITE(NULOUT,9990) 'SO3      ',SIZE(SO3)   ,SHAPE(SO3)
    ENDIF
    ALLOCATE(BFACT1(NSPEC2))
    ALLOCATE(BFACT2(NSPEC2))
    WRITE(NULOUT,9990) 'BFACT1   ',SIZE(BFACT1),SHAPE(BFACT1)
    WRITE(NULOUT,9990) 'BFACT2   ',SIZE(BFACT2),SHAPE(BFACT2)
  endif
ENDIF

!     ------------------------------------------------------------------
!     2. Allocate arrays for background in French OI Canari
!        --------------------------------------------------

IF ( LCANARI ) THEN
  ALLOCATE(ESIG (NFLEVG*2+5,NGPTOT))
  WRITE(NULOUT,9990) 'ESIG     ',SIZE(ESIG),SHAPE(ESIG)
ELSE
  ALLOCATE(ESIG(1,NGPTOT))
  WRITE(NULOUT,9990) 'ESIG     ',SIZE(ESIG),SHAPE(ESIG)
ENDIF

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUALGES

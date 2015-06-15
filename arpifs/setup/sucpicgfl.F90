SUBROUTINE SUCPICGFL(YDGFL)

!**** *SUCPICGFL*  - copy initial conditions of CHEM/TRAC GFL fields  e the upper air grid-point fields from GRIB

!     Purpose.
!     --------
!            copy initial conditions of CHEM/TRAC GFL fields 

!**   Interface.
!     ----------
!        *CALL *SUCPICGFL
!
!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Johannes Flemming *ECMWF*
! 
!     Modifications.
!     --------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMVERT  , ONLY : YRVAB  
USE YOM_YGFL , ONLY : YGFL
USE YOMCHEM  , ONLY : YRCHEM
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
INTEGER(KIND=JPIM) :: J, JGFL, JLEV, JSTGLO, ICEND, ISTC, IBL, IQ, IOZONE, IO3_CHEM, IO3S_CHEM 
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZALPHA1, ZALPHA2 ,  ZPLEV 
REAL(KIND=JPRB) :: ZPTROP(YRDIM%NPROMA), ZT(YRDIM%NPROMA,YRDIMV%NFLEVG),ZQ(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPAPM1(YRDIM%NPROMA,YRDIMV%NFLEVG) 
INTEGER(KIND=JPIM) :: ITROPL(YRDIM%NPROMA)

#include "abor1.intfb.h"
#include "troplev.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUCPICGFL',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & LCHEM_ANAO3=>YRCHEM%LCHEM_ANAO3, LCHEM_TROPO=>YRCHEM%LCHEM_TROPO, &
 & NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YDGFL%GFL)
 
! use ozone analysis in startopshere for chemistry  
IF (LCHEM_ANAO3) THEN

  WRITE(NULOUT,'(A)') ' USE OZONE ANALYSIS FOR CHEMISTRY OZONE IN STRATOSPHERE'
  IOZONE=-999
  IO3_CHEM = -999 
  IO3S_CHEM = -999 
  IQ = -999 
  DO JGFL=1,NUMFLDS
   IF( YCOMP(JGFL)%IGRBCODE  ==  203  ) IOZONE = JGFL 
   IF( YCOMP(JGFL)%IGRBCODE  ==  133  ) IQ = JGFL 
   IF( YCOMP(JGFL)%CNAME  == "O3"  ) IO3_CHEM = JGFL 
   IF( YCOMP(JGFL)%CNAME  == "O3S"  ) IO3S_CHEM = JGFL 
  ENDDO   

  IF ( ANY ( (/ IO3_CHEM,IO3S_CHEM,IOZONE,IQ /)  <=  0 )) THEN 
    WRITE (NULOUT,*) ' IN SUCPICGFL - NOT DEFINED   IOZONE, IO3_CHEM , IO3S_CHEM , IQ ',  IOZONE, IO3_CHEM , IO3S_CHEM , IQ
    CALL ABOR1 ( "IN SUCPICGFL - NOT DEFINED O3, O3S or 203 133 " )
  ENDIF 

  DO JSTGLO=1,NGPTOT,NPROMA
    ICEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
    ISTC  = 1
    IBL   = (JSTGLO-1)/NPROMA+1

    IF (LCHEM_TROPO ) THEN
      DO JLEV=1,NFLEVG
! this is a shortcur as surface presser is not avilable - pressue coordinate in stratopshere 
        ZPAPM1(ISTC:ICEND,JLEV) = YRVAB%VAH(JLEV) + YRVAB%VBH(JLEV) * 101300.0_JPRB  
        ZQ(ISTC:ICEND,JLEV) = GFL(ISTC:ICEND,JLEV,YCOMP(IQ)%MP,IBL)  
        ZT(ISTC:ICEND,JLEV) = 999._JPRB 
      ENDDO   
! humidity tropopause only - true
      CALL TROPLEV(NPROMA, ISTC, ICEND, NFLEVG ,.TRUE.,ZT,ZQ,ZPAPM1,ITROPL)
      DO J=ISTC,ICEND 
        ZPTROP(J)=ZPAPM1(J,ITROPL(J))
      ENDDO
    ELSE
! Fixed ZPTROP based on latitude
      DO J=ISTC,ICEND
        ZPTROP(J) = 24000_JPRB - 14800_JPRB * (COS(YRGSGEOM_NB%GELAT(JSTGLO+J-1)))**4_JPIM
      ENDDO 
    ENDIF  
  
    DO JLEV=1,NFLEVG
      ZPLEV = YRVAB%VAH(JLEV) + YRVAB%VBH(JLEV) * 101300.0_JPRB 
      DO J=ISTC,ICEND
        IF (  ZPLEV <  ZPTROP(J)  )  THEN
          GFL(J,JLEV,YCOMP(IO3_CHEM)%MP,IBL) = GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL)   
          GFL(J,JLEV,YCOMP(IO3S_CHEM)%MP,IBL) = GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL) 
        ENDIF
        IF ( ZPLEV < ZPTROP(J) + 5000.0_JPRB .AND. ZPLEV >=  ZPTROP(J) )  THEN
          ZALPHA2=  (ZPLEV -  ZPTROP(J) ) / 5000.0_JPRB    
          ZALPHA1=  1.0 - ZALPHA2 
          GFL(J,JLEV,YCOMP(IO3_CHEM)%MP,IBL) = ZALPHA2 * GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL) + & 
  &             ZALPHA1 * GFL(J,JLEV,YCOMP(IO3_CHEM)%MP,IBL)
          GFL(J,JLEV,YCOMP(IO3S_CHEM)%MP,IBL) = ZALPHA2 * GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL) + & 
  &             ZALPHA1 * GFL(J,JLEV,YCOMP(IO3S_CHEM)%MP,IBL)
         ENDIF
       ENDDO   
     ENDDO   
   ENDDO   
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUCPICGFL',1,ZHOOK_HANDLE)

END SUBROUTINE SUCPICGFL

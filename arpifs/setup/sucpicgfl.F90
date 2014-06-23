SUBROUTINE SUCPICGFL

!**** *SUCPICGFL*  - copy initial conditions of CHEM/GRG/TRAC GFL fields  e the upper air grid-point fields from GRIB

!     Purpose.
!     --------
!            copy initial conditions of CHEM/GRG/TRAC GFL fields 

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMVERT  , ONLY : YRVAB  
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMCHEM  , ONLY : YRCHEM
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM) :: J, JGFL, JLEV, JSTGLO, ICEND, ISTC, IBL, IOZONE, IO3_CHEM, IO3S_CHEM 
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZALPHA1, ZALPHA2 , ZPTROP, ZPLEV 


ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NCHEM=>YGFL%NCHEM, YCOMP=>YGFL%YCOMP, &
 & GFL=>YRGFL%GFL, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & LCHEM_ANAO3=>YRCHEM%LCHEM_ANAO3)
IF (LHOOK) CALL DR_HOOK('SUCPICGFL',0,ZHOOK_HANDLE)
 
! use ozone analysis in startopshere for chemistry  
IF (LCHEM_ANAO3) THEN

  WRITE(NULOUT,'(A)') ' USE OZONE ANALYSIS FOR CHEMISTRY OZONE IN STRATOSPHERE'
  IOZONE=-999
  DO JGFL=1,YGFL%NUMFLDS
   IF(YCOMP(JGFL)%IGRBCODE  ==  203  ) IOZONE = JGFL 
  ENDDO
  IO3_CHEM = -999 
  IO3S_CHEM = -999 
  DO JGFL=1,NCHEM 
   IF( YCOMP(JGFL)%CNAME  == "O3"  ) IO3_CHEM = JGFL 
   IF( YCOMP(JGFL)%CNAME  == "O3S"  ) IO3S_CHEM = JGFL 
  ENDDO   




! has to be improved, level 26 equal 122 hpa 
 DO JSTGLO=1,NGPTOT,NPROMA
   ICEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
   ISTC  = 1
   IBL   = (JSTGLO-1)/NPROMA+1

! use same ZPTROP for NPROMA junk
   ZPTROP=23000_JPRB - 14800_JPRB * (COS(YRGSGEOM_NB%GELAT(JSTGLO)))**4_JPIM
   DO JLEV=1,NFLEVG
     ZPLEV = YRVAB%VAH(JLEV) + YRVAB%VBH(JLEV) * 101300.0_JPRB 
     IF (  ZPLEV <  ZPTROP  )  THEN
       DO J=ISTC,ICEND
       GFL(J,JLEV,YCOMP(IO3_CHEM)%MP,IBL) = GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL)   
       GFL(J,JLEV,YCOMP(IO3S_CHEM)%MP,IBL) = GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL) 
       ENDDO
     ENDIF
     IF ( ZPLEV < ZPTROP + 5000.0_JPRB .AND. ZPLEV >=  ZPTROP )  THEN
       ZALPHA2=  (ZPLEV -  ZPTROP ) / 5000.0_JPRB    
       ZALPHA1=  1.0 - ZALPHA2 
       DO J=ISTC,ICEND
         GFL(J,JLEV,YCOMP(IO3_CHEM)%MP,IBL) = ZALPHA2 * GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL) + & 
  &           ZALPHA1 * GFL(J,JLEV,YCOMP(IO3_CHEM)%MP,IBL)
         GFL(J,JLEV,YCOMP(IO3S_CHEM)%MP,IBL) = ZALPHA2 * GFL(J,JLEV,YCOMP(IOZONE)%MP,IBL) + & 
  &           ZALPHA1 * GFL(J,JLEV,YCOMP(IO3S_CHEM)%MP,IBL)
       ENDDO
     ENDIF
   ENDDO   
 ENDDO   
ENDIF

IF (LHOOK) CALL DR_HOOK('SUCPICGFL',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE SUCPICGFL

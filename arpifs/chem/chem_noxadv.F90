#ifdef RS6K
@PROCESS NOCHECK
#endif

SUBROUTINE CHEM_NOXADV(YDGEOMETRY,YGFL,KMODE,PGFL,PGFLT1)
!
!     Purpose.   fill NOXA array before advection (KMODE=1) 
!                fill NO and NO2 array after advection (KMODE=1)                
!     --------   
!
!*   Interface.
!     ----------
!
!        *CALL* *TRACMF (KMODE, PGFL, PGFLT1 )
!
!     Explicit arguments :
!        --------------------
!
!
!!     INPUT/OUTPUT:
!     -------------
!        PGFL       : GFL variables buffer t0 t1
!        PGFLT1       : GFL variables buffer t + dt
!
!        Implicit arguments :  None.
!        --------------------
!
!     Method.
!     -------
!     - compute NOx= NO+NO2 
!     - compute NO and NO2 from advected NOx using the NO/NOx ratio 
!       before advection 
!
!     Externals.   See includes below.
!     ----------
!
!
!     Author.
!     -------
!        Johannes Flemming   *ECMWF*
!
! Modifications
! -------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOMVERT  , ONLY : YRVAB  

IMPLICIT NONE

! arguments

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TYPE_GFLD)   ,INTENT(INOUT) :: YGFL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM,YDGEOMETRY%YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM1, &
 & YDGEOMETRY%YRDIM%NGPBLKS) 
INTEGER(KIND=JPIM), INTENT(IN) :: KMODE 

! local arrays
INTEGER(KIND=JPIM) :: JGFL ,IST, IBL, JROF, JLEV, ICEND, IEND, JKGLO, JLEV_TROP
INTEGER(KIND=JPIM) :: INO, INO2, INO3, IHNO4, IN2O5, INOXA 
REAL(KIND=JPRB)    :: ZRMR, ZRMNO, ZRMNO2, ZRMNO3, ZRMHNO4, ZRMN2O5,  ZNOXRAT, ZNOXA, ZNOXMIN 
REAL(KIND=JPRB)    :: ZPTROP, ZPLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('CHEM_NOXADV',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, &
 & YCHEM=>YGFL%YCHEM, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT)
!* find index for NO NO2 and NOXA
INO   =-9999
INO2  =-9999
INO3  =-9999
IHNO4  =-9999
IN2O5  =-9999
INOXA =-9999
DO JGFL = 1, NCHEM
  IF (TRIM(YCHEM(JGFL)%CNAME) == 'NO' )   INO=JGFL
  IF (TRIM(YCHEM(JGFL)%CNAME) == 'NO2' )  INO2=JGFL
  IF (TRIM(YCHEM(JGFL)%CNAME) == 'NO3' )  INO3=JGFL
  IF (TRIM(YCHEM(JGFL)%CNAME) == 'HNO4' .OR. TRIM(YCHEM(JGFL)%CNAME) == 'HO2NO2') IHNO4=JGFL
  IF (TRIM(YCHEM(JGFL)%CNAME) == 'N2O5' ) IN2O5=JGFL
 IF (TRIM(YCHEM(JGFL)%CNAME) == 'NOXA' ) INOXA=JGFL
ENDDO

ZRMR = YCHEM(INO2)%RMOLMASS / YCHEM(INO)%RMOLMASS
ZRMNO   = 1_JPRB/ YCHEM(INO)%RMOLMASS
ZRMNO2  = 1_JPRB/ YCHEM(INO2)%RMOLMASS
ZRMNO3  = 1_JPRB/ YCHEM(INO3)%RMOLMASS
ZRMHNO4 = 1_JPRB/ YCHEM(IHNO4)%RMOLMASS
ZRMN2O5 = 2_JPRB / YCHEM(IN2O5)%RMOLMASS


IF (ANY( (/ INO, INO2, INOXA /)    == -9999)) THEN
   CALL ABOR1(' INO, INO2, INOX not defined ')
ENDIF 

ZNOXMIN=1.0E-35_JPRB 
! ratio of molar mass NO2 NO
ZRMR = YCHEM(INO2)%RMOLMASS / YCHEM(INO)%RMOLMASS

! ZPTROP: lower pressure level where NOXA tracer should be filled
ZPTROP = 32000_JPRB 

! fill noxa array
IF (KMODE == 1 ) THEN 
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IST=1
    IEND=ICEND

    ! Only conserve NOx mass in stratosphere.
    DO JROF=IST,IEND
      !ZPTROP = 28000_JPRB - 11000_JPRB * (COS(YRGSGEOM_NB%GELAT(JKGLO+JROF-1)))**4_JPIM
 
      DO JLEV = 1,NFLEVG
        ! this is a shortcut as surface pressure is not avilable - pressue coordinate in stratopshere 
        ZPLEV = YRVAB%VAH(JLEV) + YRVAB%VBH(JLEV) * 101300.0_JPRB 
        IF (ZPLEV< ZPTROP) THEN
          JLEV_TROP = JLEV
        ELSE
          ! level found; exit this loop
          CYCLE
        ENDIF
      ENDDO
      
      DO JLEV=1,JLEV_TROP
        PGFL(JROF,JLEV,YCHEM(INOXA)%MP,IBL) = MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO2)%MP,IBL)) +&
 &      ZRMR * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO)%MP,IBL)) 
        PGFL(JROF,JLEV,YCHEM(INOXA)%MP9,IBL) = MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO2)%MP9,IBL)) +&
 &      ZRMR * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO)%MP9,IBL)) 
!        PGFL(JROF,JLEV,YCHEM(INOXA)%MP,IBL)  =    ZRMNO2 * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO2)%MP,IBL))   + & 
!        &                                         ZRMNO  * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO)%MP,IBL))  ! + &
!        &                                         ZRMNO3  * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO)%MP,IBL))  + &
!        &                                         ZRMHNO4  * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO)%MP,IBL)) + &
!        &                                         ZRMN2O5  * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO)%MP,IBL))   
!        PGFL(JROF,JLEV,YCHEM(INOXA)%MP9,IBL) =   ZRMNO2  * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO2)%MP9,IBL)) + &
!                                                 ZRMNO   * MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO)%MP9,IBL)) 
      ENDDO

!VH set the rest to zero     
      DO JLEV=JLEV_TROP+1,NFLEVG
          PGFL(JROF,JLEV,YCHEM(INOXA)%MP,IBL) = 0.0 
          PGFL(JROF,JLEV,YCHEM(INOXA)%MP9,IBL) = 0.0
      ENDDO
    ENDDO
  ENDDO

! KMODE = 2
ELSE

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IST=1
    IEND=ICEND

    DO JROF=IST,IEND

      ! Find index for simple tropopause level definition...
      !ZPTROP = 28000_JPRB - 11000_JPRB * (COS(YRGSGEOM_NB%GELAT(JKGLO+JROF-1)))**4_JPIM
      DO JLEV = 1,NFLEVG
        ZPLEV = YRVAB%VAH(JLEV) + YRVAB%VBH(JLEV) * 101300.0_JPRB 
        IF (ZPLEV< ZPTROP) THEN
          JLEV_TROP = JLEV
        ELSE
          ! level found; exit this loop
          CYCLE
        ENDIF
      ENDDO
!VH Only upper levels to be updated - remove two levels to be sure.
      DO JLEV=1,JLEV_TROP-2
!       old ratio
!        ZNOXA = ZRMR * MAX(ZNOXMIN, PGFL(JROF,JLEV,YCHEM(INO)%MP,IBL )) / MAX(ZNOXMIN,PGFL(JROF,JLEV,YCHEM(INO2)%MP,IBL) )  
!       new ratio
        ZNOXA   = ZRMR*MAX(ZNOXMIN, PGFLT1(JROF,JLEV,YCHEM(INO)%MP1,IBL )) +&
 &                MAX(ZNOXMIN,PGFLT1(JROF,JLEV,YCHEM(INO2)%MP1,IBL) )  
        ZNOXRAT = MAX(ZNOXMIN,PGFLT1(JROF,JLEV,YCHEM(INOXA)%MP1,IBL)) / ZNOXA 
! make sure that ZRMR* NO + NO2 after SL equals NOXA after SL   
        PGFLT1(JROF,JLEV,YCHEM(INO2)%MP1,IBL) = ZNOXRAT  * MAX(ZNOXMIN,PGFLT1(JROF,JLEV,YCHEM(INO2)%MP1,IBL)) 
        PGFLT1(JROF,JLEV,YCHEM(INO)%MP1,IBL) =  ZNOXRAT  * MAX(ZNOXMIN,PGFLT1(JROF,JLEV,YCHEM(INO)%MP1,IBL))  
      ENDDO
    ENDDO
  ENDDO

ENDIF 


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_NOXADV',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_NOXADV 

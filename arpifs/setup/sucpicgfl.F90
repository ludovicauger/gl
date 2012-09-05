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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL,YGFLC, YCHEM, NCHEM, NGRG, YGRG
USE CHEM_MIX, ONLY : LCHEM_ANAO3
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM) :: J, JGFL, JGFL1, JLEV, JSTGLO, ICEND, ISTC, IBL, IOZONE, IO3_CHEM
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZALPHA1, ZALPHA2 


IF (LHOOK) CALL DR_HOOK('SUCPICGFL',0,ZHOOK_HANDLE)
 
! use ozone analysis in startopshere for chemistry  
IF (LCHEM_ANAO3) THEN

  WRITE(NULOUT,'(A)') ' USE OZONE ANALYSIS FOR CHEMISTRY OZONE IN STRATOSPHERE'
  IOZONE=-999
  DO JGFL=1,YGFL%NUMFLDS
   IF(YGFLC(JGFL)%IGRBCODE  ==  203  ) IOZONE = JGFL 
  ENDDO
  IO3_CHEM = -999   
  DO JGFL=1,NCHEM 
   IF( YGFLC(JGFL)%CNAME  == "O3"  ) IO3_CHEM = JGFL 
  ENDDO   
! has to be improved, level 26 equal 122 hpa 
 DO JSTGLO=1,NGPTOT,NPROMA
   ICEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
   ISTC  = 1
   IBL   = (JSTGLO-1)/NPROMA+1
   DO JLEV=1,30
     IF ( JLEV < 26 )  THEN
       DO J=ISTC,ICEND
       GFL(J,JLEV,YGFLC(IO3_CHEM)%MP,IBL) =   GFL(J,JLEV,YGFLC(IOZONE)%MP,IBL) 
       ENDDO
     ENDIF
     IF ( JLEV >=  26 .AND.  JLEV <= 31  )  THEN
       ZALPHA2= FLOAT (31 - JLEV) / FLOAT (31 - 26)   
       ZALPHA1= FLOAT (JLEV - 26) / FLOAT (31 - 26)
       DO J=ISTC,ICEND
         GFL(J,JLEV,YGFLC(IO3_CHEM)%MP,IBL) = ZALPHA2 * GFL(J,JLEV,YGFLC(IOZONE)%MP,IBL) + & 
  &           ZALPHA1 * GFL(J,JLEV,YGFLC(IO3_CHEM)%MP,IBL)
       ENDDO
     ENDIF
   ENDDO   
 ENDDO   
ENDIF

IF ( NCHEM > 0 .AND. NGRG > 0 ) THEN 
  DO JGFL = 1, NGRG 
! take IC from Chemistry
!  find corresponding YCHEM field 
    DO JGFL1 = 1, NCHEM 
      IF ( TRIM(YCHEM(JGFL1)%CNAME) ==  TRIM(YGRG(JGFL)%CNAME) .OR. &
       &  (TRIM(YCHEM(JGFL1)%CNAME) == 'O3'   .AND. TRIM(YGRG(JGFL)%CNAME) == 'GO3')   .OR. &
       &  (TRIM(YCHEM(JGFL1)%CNAME) == 'CH2O' .AND. TRIM(YGRG(JGFL)%CNAME) == 'For') ) THEN
       IF (YGRG(JGFL)%NREQIN == 0 ) THEN
!         WRITE(NULOUT,*) ' IC cp CHEM -> GRG ',  YGRG(JGFL)%CNAME , YCHEM(JGFL1)%CNAME 
         GFL(:,:,YGRG(JGFL)%MP,:) = GFL(:,:,YCHEM(JGFL1)%MP,:) 
       ELSE
! overwrite chemistry if IC available  
!         WRITE(NULOUT,*) ' IC cp GRG -> CHEM ',  YGRG(JGFL)%CNAME , YCHEM(JGFL1)%CNAME 
        GFL(:,:,YCHEM(JGFL1)%MP,:) =  GFL(:,:,YGRG(JGFL)%MP,:)  
       ENDIF
     ENDIF   
   ENDDO
 ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('SUCPICGFL',1,ZHOOK_HANDLE)

END SUBROUTINE SUCPICGFL


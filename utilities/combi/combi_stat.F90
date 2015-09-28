      SUBROUTINE COMBI_STAT(NRPERT)
!
!**** *COMBI_STAT*   COMBI tool
!
!     Purpose.
!     --------
!          This subroutine computes the coefficient to be used in the Singular 
!          Vectors combination in the PEACE framework.
!
!**   Interface.
!     ----------
!        *CALL* *COMBI_STAT(..)
!
!        Explicit arguments :
!        --------------------
!        OUTPUT:
!          PCOEFF : coefficient to be used in the SVs combination.
!        INPUT:
!          NRPERT : 1 for SV, 2 for breeding
!
!     Method.
!     -------
!        See documentation
!
!     Externals.
!     ----------
!        None
!
!     Reference.
!     ----------
!        PEACE documentation.
!
!     Author.
!     -------
!        J. NICOLAU (METEO FRANCE/DPREVI/COMPAS/P) 
!
!     Modifications.
!     --------------
!        Original : DECEMBER 2004.
!        Janvier 2007 : C. Labadie - redefinition des types selon ARPEGE
!                                    passage en implicit none
!        Aout 2007 : L. Descamps - introduction du calcul d un deuxieme 
!                                    coefficient pour le breeding
!        July 2013 : P. Cébron - implementation of coding standards
!                                  and GRIB API and optimization/OpenMP
!  ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE YOMLUN ,ONLY : NULOUT, NULERR
USE GRIB_API
! ------------------------------------------------------------------
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)              :: NRPERT
INTEGER(KIND=JPIM),PARAMETER               :: NVAR=5_JPIM ! number of variables
INTEGER(KIND=JPIM),PARAMETER               :: NVARV=NVAR-1_JPIM ! ...minus humidity, non used
INTEGER(KIND=JPIM)                         :: NBVECT,NBPERT,NBCL,NBCL2,NPOINT ! resp. number of SV, members, perturbations, 
                                                                              ! perturbations+1, grid values
INTEGER(KIND=JPIM)                         :: JVAR,JRUN,IPERT1,IPERT2,IPER1,IPER2
INTEGER(KIND=JPIM)                         :: NBLEVL(NVAR),NBLEV(NVAR),NLEVMAX(NVAR) ! for levels
INTEGER(KIND=JPIM)                         :: NSIZEPACK ! number of level packets and size of one for OpenMP
REAL(KIND=JPRB)                            :: RGRADINFL=0._JPRB
REAL(KIND=JPRB)                            :: RCOEFFMAX,PCOEFF,COEFF_PTUV(NVARV) ! inflation coefficients
REAL(KIND=JPRB)                            :: RC(NVARV) ! weight of SV zones, order P T U V
REAL(KIND=JPRB)                            :: RCP,RCT,RCU,RCV
REAL(KIND=JPRB)                            :: ZHOOK_HANDLE ! doctor hook
CHARACTER(LEN=3_JPIM)                      :: CPER*3,PRENAME*5,MFORM*15 ! for file's names and format
LOGICAL			                        		   :: LVERB=.FALSE. ! verbose boolean
LOGICAL			                         	     :: LMIRROR=.TRUE. ! false: simplex perturbations
LOGICAL                                    :: LMODERN=.FALSE. ! true : new breeding, computing with the analysis
LOGICAL                                    :: LINFLTOT=.FALSE.
! ------------------------------------------------------------------   
REAL(KIND=JPRB), ALLOCATABLE               :: PTUV(:,:,:,:) ! contains fields pressure, temperature, composants of wind
REAL(KIND=JPRB), ALLOCATABLE               :: PERT_PTUV(:,:,:,:) ! idem for perturbations
REAL(KIND=JPRB), ALLOCATABLE               :: INFL_PTUV(:,:,:) ! idem for quotient between spread and uncertainty
CHARACTER (LEN=20_JPIM), ALLOCATABLE       :: CNAME(:) ! for file's names
! --------------------------------------------------------------------
#include "abor1.intfb.h"
! --------------------------------------------------------------------
NAMELIST/NAMENS/NBPERT,NBLEV,NBLEVL,NLEVMAX,NBVECT,LVERB,NSIZEPACK,LMIRROR,RGRADINFL,LINFLTOT
NAMELIST/NAMSTAT/RCT,RCU,RCV,RCP,RCOEFFMAX
!
IF (LHOOK) CALL DR_HOOK('COMBI_STAT',0_JPIM,ZHOOK_HANDLE)
!
WRITE(NULOUT,'('' [COMBI_STAT] ---- START ---- NRPERT : '',I1)') NRPERT
!
OPEN(4_JPIM,FILE='namcombi')
READ(4_JPIM,NAMENS)
READ(4_JPIM,NAMSTAT)
CLOSE (4_JPIM)
!
RC(2_JPIM)=RCT
RC(3_JPIM)=RCU
RC(4_JPIM)=RCV
RC(1_JPIM)=RCP
NBCL=NBPERT+1_JPIM
SELECT CASE (NRPERT)
  CASE (1_JPIM)
    PRENAME='ICLR_'
    NBCL2=NBCL
    IPER1=0_JPIM
    IPER2=0_JPIM
  CASE (2_JPIM)
    PRENAME='BMLR_'
    IF(LMIRROR)THEN
      NBCL2=NBPERT+NBCL
      IPER1=1_JPIM
    ELSE
      NBCL2=NBCL
      IPER1=0_JPIM
      IF (.NOT. LMODERN) THEN
        WRITE(NULOUT,'('' [COMBI_STAT] WARNING : breeding computed through analysis'')')
        LMODERN=.TRUE.
      ENDIF
    ENDIF
    IF(LMODERN)THEN
      IPER2=0_JPIM
    ELSE
      IPER2=1_JPIM
    ENDIF
  CASE DEFAULT
    CALL ABOR1('ERROR : WRONG NRPERT') 
END SELECT
!
ALLOCATE(CNAME(0_JPIM:NBCL2))
CNAME(0_JPIM)="sigma"
DO JRUN=1_JPIM, NBCL2
  WRITE(CPER,FMT='(I3.3)') JRUN-1_JPIM
  CNAME(JRUN)=PRENAME//TRIM(ADJUSTL(CPER))//'.grb'
  IF (LVERB) WRITE(NULOUT,'('' [COMBI_STAT] JRUN = '',I3,'' NAME = '',A)') JRUN,CNAME(JRUN)
ENDDO

CALL GET_GRIB_DATA() ! read the input grib files

DEALLOCATE(CNAME)
!
!   Perturbations
!   -------------
!
WRITE(NULOUT,'('' [COMBI_STAT] NBPERT = '',I3)') NBPERT
ALLOCATE(PERT_PTUV(NPOINT,NBLEVL(2_JPIM),NVARV,2_JPIM:NBCL))

!$OMP PARALLEL 
!$OMP DO PRIVATE(IPERT1,IPERT2)
DO JRUN=2_JPIM, NBCL
  IPERT1=JRUN+IPER1*(JRUN-2_JPIM) ! JRUN (IPER1=0) or 2*(JRUN-1) (IPER1=1)
  IPERT2=1_JPIM+IPER2*IPERT1 ! analysis (IPER2=0) or 2*JRUN-1 (IPER1=1 and IPER2=1)
  DO JVAR=1_JPIM,NVARV
    PERT_PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR,JRUN)=PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR,IPERT1)-PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR,IPERT2)
  ENDDO
ENDDO
!$OMP END DO NOWAIT
!
!   Traitement (computing the inflation factor : spread must remain lower than uncertainty)
!   ----------
!
!$OMP SINGLE
ALLOCATE(INFL_PTUV(NPOINT,NBLEVL(2_JPIM),NVARV))
!$OMP END SINGLE

!$OMP DO
DO JVAR=1_JPIM,NVARV
    INFL_PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR)=&
      & SUM(PERT_PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR,:)*PERT_PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR,:),3_JPIM)/&
      & (PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR,0_JPIM)*PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR,0_JPIM))
ENDDO
!$OMP END DO

!$OMP DO
DO JVAR=1_JPIM,NVARV
  COEFF_PTUV(JVAR)=RC(JVAR)*SQRT(NBPERT/MAXVAL(INFL_PTUV(:,1_JPIM:NBLEVL(JVAR),JVAR)))
ENDDO
!$OMP END PARALLEL 

DEALLOCATE(PERT_PTUV)
DEALLOCATE(PTUV)
DEALLOCATE(INFL_PTUV)

PCOEFF=MINVAL(COEFF_PTUV)

WRITE(NULOUT,'('' [COMBI_STAT] COEFFP = '',F6.2,'' COEFFU '',F6.2,'' COEFFV '',F6.2,'' COEFFT '',F6.2)') &
& COEFF_PTUV(1_JPIM),COEFF_PTUV(3_JPIM),COEFF_PTUV(4_JPIM),COEFF_PTUV(2_JPIM)

!* writing the inflation factor *!
OPEN(4_JPIM,FILE='N_namcombi',POSITION='append')
SELECT CASE (NRPERT)
  CASE (1_JPIM)
    PCOEFF=MIN(RCOEFFMAX,real(MAX(7_JPIM,FLOOR(PCOEFF)),JPRB))
    IF(PCOEFF>=10.0_JPRB) THEN
      MFORM='(T4,a8,f5.2,a1)'
    ELSE
      MFORM='(T4,a8,f4.2,a1)'
    ENDIF
    WRITE(NULOUT,'('' [COMBI_STAT] RCOEFFVS  = '',F5.2)') PCOEFF
    WRITE(4_JPIM,'(T2,a10)')'&NAMCOEFVS'
    WRITE(4_JPIM,FMT=MFORM)'RCOEFVS=',PCOEFF,','
  CASE (2_JPIM)
    IF(.NOT.(LMODERN)) PCOEFF=PCOEFF*2_JPRB
    PCOEFF=MIN(1._JPRB,REAL(FLOOR(PCOEFF*100_JPRB),JPRB)/100._JPRB)
    MFORM='(T4,a8,f4.2,a1)'
    WRITE(NULOUT,'('' [COMBI_STAT] RCOEFBM  = '',F5.2)') PCOEFF
    WRITE(4_JPIM,'(T2,a10)')'&NAMCOEFBM'
    WRITE(4_JPIM,FMT=MFORM)'RCOEFBM=',PCOEFF,','
END SELECT
WRITE(4_JPIM,'(a1)')"/"
CLOSE(4_JPIM)
WRITE(NULOUT,'('' [COMBI_STAT] ---- END ---- '')')

IF (LHOOK) CALL DR_HOOK('COMBI_STAT',1_JPIM,ZHOOK_HANDLE)

!-----------
CONTAINS

  ! read the grib files
  SUBROUTINE GET_GRIB_DATA()
  !
  IMPLICIT NONE
  !
  INTEGER(KIND=JPIM),DIMENSION(0:NBCL2)::ICENTRE ! number of center for each member and sigma
  INTEGER(KIND=JPIM)::NPOINT2,JRUN ! number of values and loop
  REAL(KIND=JPRB) :: ZHOOK_HANDLE1 ! doctor hook
  !
  IF (LHOOK) CALL DR_HOOK('COMBI_STAT%GET_GRIB_DATA',0,ZHOOK_HANDLE1)
  !
  ! find the origin of grib
  CALL INIT_LECT_GRIB(CNAME(0_JPIM),ICENTRE(0_JPIM),NPOINT)
  CALL INIT_LECT_GRIB(CNAME(1_JPIM),ICENTRE(1_JPIM),NPOINT2)
  IF (NPOINT/=NPOINT2) CALL ABOR1("GET_GRIB_DATA: error, numbers of values different")
  ICENTRE(2_JPIM:NBCL2)=ICENTRE(1_JPIM)
  !
  ! allocate fields array and fill it
  ALLOCATE(PTUV(NPOINT,NBLEVL(2_JPIM),NVARV,0_JPIM:NBCL2))
  DO JRUN=0_JPIM,NBCL2
    CALL LECT_GRIB(JRUN,ICENTRE(JRUN))
  ENDDO
  !
  IF (LHOOK) CALL DR_HOOK('COMBI_STAT%GET_GRIB_DATA',1,ZHOOK_HANDLE1)
  !
  END SUBROUTINE GET_GRIB_DATA

!--------------
  ! exhibits the origin center of grib
  SUBROUTINE INIT_LECT_GRIB(HGRIB,KCENTER,NBVAL)
  !
  IMPLICIT NONE
  !
  CHARACTER(LEN=*),INTENT(IN) :: HGRIB ! grib's name
  INTEGER(KIND=JPIM),INTENT(OUT)::KCENTER,NBVAL ! numbers of center and values
  INTEGER(KIND=JPIM)::IFILE,IGRIB,IRET,ICENTER ! grib (temp.) variables
  REAL(KIND=JPRB) :: ZHOOK_HANDLE2 ! doctor hook
  !
  IF (LHOOK) CALL DR_HOOK('COMBI_STAT%INIT_LECT_GRIB',0,ZHOOK_HANDLE2)
  !
  WRITE (NULOUT,'(A)') HGRIB
  CALL GRIB_OPEN_FILE(IFILE,HGRIB,'r')
  CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
  CALL GRIB_GET(IGRIB,'centre',ICENTER,IRET)
  IF (IRET /= 0)  CALL ABOR1('INIT_LECT_GRIB: Error in reading center')
  SELECT CASE (ICENTER)
    CASE (98)
      WRITE (NULOUT,'(A)') ' | Grib file from European Center for Medium-range Weather Forecast'
      KCENTER = 1_JPIM
    CASE (85)
      KCENTER = 0_JPIM
      WRITE (NULOUT,'(A)') ' | Grib file from French Weather Service - Arpege model'
    CASE DEFAULT
      CALL ABOR1('INIT_LECT_GRIB: GRIB FILE FORMAT NOT SUPPORTED, ARPEGE AND ECMWF ONLY')
  END SELECT
  CALL GRIB_GET_SIZE(IGRIB,'values',NBVAL,IRET)
  CALL GRIB_RELEASE(IGRIB)
  CALL GRIB_CLOSE_FILE(IFILE)
  !
  IF (LHOOK) CALL DR_HOOK('COMBI_STAT%INIT_LECT_GRIB',1,ZHOOK_HANDLE2)
  !
  END SUBROUTINE INIT_LECT_GRIB
!
!------------
  ! fill the array "PTUV" from the member's grib
  SUBROUTINE LECT_GRIB(KRUN,KCENTRE)
  !
  IMPLICIT NONE
  !
  INTEGER(KIND=JPIM),INTENT(IN)::KRUN,KCENTRE ! resp. numbers of member and center
  INTEGER(KIND=JPIM),DIMENSION(NVARV*2_JPIM),PARAMETER :: PARAM=(/2_JPIM,11_JPIM,33_JPIM,34_JPIM,&
  & 152_JPIM,130_JPIM,131_JPIM,132_JPIM/) ! grib numbers for this variables (Arpege first, ECMWF next)
  INTEGER(KIND=JPIM) :: IRET,NIDX,IGRIB ! grib (temp.) variables
  INTEGER(KIND=JPIM) :: NBLEVEL ! number of levels in grib
  INTEGER(KIND=JPIM) :: JLEV,JVAR ! loop
  REAL(KIND=JPRB) :: ZHOOK_HANDLE3 ! doctor hook
  !
  IF (LHOOK) CALL DR_HOOK('COMBI_STAT%LECT_GRIB',0,ZHOOK_HANDLE3)
  !
  ! index on parameters and levels
  CALL GRIB_INDEX_CREATE(NIDX,CNAME(KRUN),'indicatorOfParameter,level',IRET)
  IF (IRET/=GRIB_SUCCESS) CALL ABOR1("LECT_GRIB: error while creating the grib index")
  !
  ! check the number of levels
  CALL GRIB_INDEX_GET_SIZE(NIDX,'level',NBLEVEL)
  IF (NBLEVEL<NBLEVL(2_JPIM)) CALL ABOR1("LECT_GRIB: error whith the number of levels")
  !
  ! for pressure
  CALL GRIB_INDEX_SELECT(NIDX,'indicatorOfParameter',PARAM(1_JPIM+KCENTRE*NVARV))
  CALL GRIB_INDEX_SELECT(NIDX,'level',KCENTRE)
  CALL GRIB_NEW_FROM_INDEX(NIDX,IGRIB, IRET)
  IF (IRET/=GRIB_SUCCESS) CALL ABOR1("LECT_GRIB: error while extracting with index")
  CALL GRIB_GET(IGRIB,'values',PTUV(:,1_JPIM,1_JPIM,KRUN),IRET)
  CALL GRIB_RELEASE(IGRIB)
  IF (IRET/=GRIB_SUCCESS) CALL ABOR1("LECT_GRIB: error while getting the grib values")
  ! if Arpege, use the log
  IF (KCENTRE==0_JPIM) PTUV(:,1_JPIM,1_JPIM,KRUN)=LOG(PTUV(:,1_JPIM,1_JPIM,KRUN))
  !
  ! others parameters
  DO JVAR=2_JPIM,NVARV
    CALL GRIB_INDEX_SELECT(NIDX,'indicatorOfParameter',PARAM(JVAR+KCENTRE*NVARV))
    DO JLEV=1_JPIM,NBLEVL(JVAR)
      CALL GRIB_INDEX_SELECT(NIDX,'level',JLEV)
      CALL GRIB_NEW_FROM_INDEX(NIDX,IGRIB, IRET)
      CALL GRIB_GET(IGRIB,'values',PTUV(:,JLEV,JVAR,KRUN),IRET)
      IF (IRET/=GRIB_SUCCESS) CALL ABOR1("LECT_GRIB: error while getting the grib values")
      CALL GRIB_RELEASE(IGRIB)
    ENDDO
  ENDDO
  ! enf of the index
  CALL GRIB_INDEX_RELEASE(NIDX)
  !
  IF (LHOOK) CALL DR_HOOK('COMBI_STAT%LECT_GRIB',1,ZHOOK_HANDLE3)
  !
  END SUBROUTINE LECT_GRIB
!
END SUBROUTINE COMBI_STAT

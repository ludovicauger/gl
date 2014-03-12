SUBROUTINE WMOVPH

!**** *WMOVPH* -

!     Purpose.
!     --------
!     Movies of physical fields

!**   Interface.
!     ----------
!        *CALL* *WMOVPH*

!        Explicit arguments :     none
!        --------------------

!     Method.
!     -------
!        See documentation

!     Author.
!     -------
!      Yves Bouteloup  *METEO-FRANCE*   (like WMOVIE)
!      Original : 93-04-01

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!      K. Yessad: Sep 2010 : Organigramme simplification.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM     ,JPIS
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NSMAX    ,NDGSAG   ,NDGENG
USE YEMDIM   , ONLY : NNOEXTZX ,NNOEXTZY
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMCT0   , ONLY : NPROC
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP
USE YOMWM    , ONLY : FTHSOR
USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,&
 & NGPTOTG  ,NGPTOT
USE YOMMP    , ONLY : MYPROC
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER :: CLCOMM *30
CHARACTER :: CLMOD*4

LOGICAL :: LLOPEN

INTEGER(KIND=JPIS) :: ISHORT(NGPTOTG)
INTEGER(KIND=JPIM) :: ISEC,ILEV,IBITS,ICOMPRESS
INTEGER(KIND=JPIM) :: IOPROC,JROF,IUSED,IVERS,JLAT,JI

REAL(KIND=JPRM) :: ZZRA,ZZRB,ZTSTEP
REAL(KIND=JPRM) :: ZSTRET,ZLOCEN,ZMUCEN,ZLATIG(NDGSAG:NDGENG-NNOEXTZY)
REAL(KIND=JPRB) :: ZFTHSORG(NGPTOTG)
REAL(KIND=JPRB) :: ZTIME,ZEPS,ZMAX,ZMIN,ZRA,ZRB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WMOVPH',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IOPROC=1

!     RECV GLOBAL FIELDS ZFTHSORG

IF (NPROC > 1) THEN
  IF (MYPROC /= IOPROC) THEN
    CALL DIWRGRID_SEND(IOPROC,1,FTHSOR,1)
  ELSE
    CALL DIWRGRID_RECV(1,FTHSOR,1,ZFTHSORG)
  ENDIF
ELSE
  ZFTHSORG(1:NGPTOT)=FTHSOR(1:NGPTOT)
ENDIF

IF (MYPROC == IOPROC) THEN
  INQUIRE (NPPPSH,OPENED=LLOPEN)

  ! Write Header of movies file: first part
  IF (.NOT.LLOPEN) THEN
    WRITE (NULOUT,*) 'WMOVPH : Writing header, unit=',NPPPSH

    CLMOD='ARP '
    IUSED=1
    IVERS=42

    ! Convert to simple precision
    ZSTRET=RSTRET
    ZLOCEN=RLOCEN
    ZMUCEN=RMUCEN
    ZLATIG(1:NDGLG-NNOEXTZY)=YRCSGLEG%RLATIG(1:NDGLG-NNOEXTZY)

    ! Write out
    WRITE (NPPPSH) IVERS,CLMOD,IUSED
    WRITE (NPPPSH) NINDAT,NSSSSS,NSTTYP,ZSTRET,ZLOCEN,ZMUCEN,NDLON-NNOEXTZX,&
      &NDGLG-NNOEXTZY,NSMAX,NFLEVG  
    ! * Latitudes of gaussian grid
    WRITE (NPPPSH) (ZLATIG(JLAT),JLAT=1,NDGLG-NNOEXTZY)
    ! * Number of points par latitude
    WRITE (NPPPSH) (NLOENG(JLAT),JLAT=1,NDGLG-NNOEXTZY)
  ENDIF

  ! Write out comments
  CLCOMM='RAYONNEMENT SORTANT'
  ISEC=NSTEP*TSTEP
  ZTIME=REAL(NSTEP,JPRB)*TSTEP/3600._JPRB
  WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC
  100 FORMAT ('WMOVPH : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).' )

  ILEV=0
  ZEPS=EPSILON(1.0_JPRB)*100._JPRB
  IBITS=16
  ICOMPRESS=0
  ZMIN=ZFTHSORG(1)
  ZMAX=ZMIN
  ZMIN=MIN(ZMIN,MINVAL(ZFTHSORG(1:NGPTOTG)))
  ZMAX=MAX(ZMAX,MAXVAL(ZFTHSORG(1:NGPTOTG)))
  IF (ZMAX-ZMIN < ZEPS) THEN
    ZRA=1.0_JPRB
  ELSE
    ZRA=65534._JPRB/(ZMAX-ZMIN)
  ENDIF
  ZRB=-ZRA*(ZMAX+ZMIN)*0.5_JPRB
  DO JROF=1,NGPTOTG
    ISHORT(JROF)=NINT(ZRA*ZFTHSORG(JROF)+ZRB)
  ENDDO

  ! Write Header of movies file: second part
  ZZRA=ZRA
  ZZRB=ZRB
  ZTSTEP=TSTEP
  WRITE (NPPPSH) NSTEP,ZTSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZZRA,ZZRB
  WRITE (NPPPSH) (ISHORT(JI),JI=1,NGPTOTG)

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WMOVPH',1,ZHOOK_HANDLE)
END SUBROUTINE WMOVPH

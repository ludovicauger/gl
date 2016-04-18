SUBROUTINE TRUNC_READ(YDGEOMETRY,KGRB3,KGRB2,CDFILE,PTRUNC3,PTRUNC2)

!*** *TRUNC_READ*
 
!   Purpose.
!   --------
!      Retrieve the vertical profiles of filtering truncation
!
!   Interface.
!   ----------
!      CALL TRUNC_READ(YDGEOMETRY,KGRB3,KGRB2,CDFILE,PTRUNC3,PTRUNC2)
!
!   Explicit arguments : 
!   -------------------- 
!      YDGEOMETRY : geometry type       
!      KGRB3 : 3D GRIB indices
!      KGRB2 : 2D GRIB indices         
!      CDFILE : truncations file name
!      PTRUNC3 : 3D truncations profiles
!      PTRUNC2 : 2D truncations profiles
!   Reference.
!   ----------
!
!   Author.
!   -------
!      Laure Raynaud (originally FLTBGVARENS)

!   Modifications.
!   --------------
!      Original   09-
!      Modified   09-11-25 S.Martinez - Fix norms violations
!      Modified   15-04-17 B. Ménétrier 
!                - Reorganization of variance filtering
!      Modified   2015-05-19 Y. Michel
!                - replace NS3D by NVA3D, correct initialization (AROME)
!-----------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK 
USE YOMCT0, ONLY : LECMWF
USE YOMLUN, ONLY : NULOUT
USE YOMVERT, ONLY : YRVAB
USE YOMJG, ONLY : JB_STRUCT
USE YOMMP0, ONLY : MYPROC
USE YOMCVA, ONLY : CVA_DATA
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB3(:)
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB2(:)
CHARACTER(LEN=*),INTENT(IN)    :: CDFILE
REAL(KIND=JPRB), INTENT(INOUT) :: PTRUNC3(:,:)
REAL(KIND=JPRB), INTENT(INOUT) :: PTRUNC2(:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM),PARAMETER :: IOMASTER=1
INTEGER(KIND=JPIM) :: IFIELD,IVAR,ILEV,IEND,ISTART,IPTJB,ITRUNC_PS,IOSTATUS
INTEGER(KIND=JPIM), ALLOCATABLE :: ITRUNC0(:),ITRUNC(:,:)
REAL(KIND=JPRB) :: ZPREF
REAL(KIND=JPRB), ALLOCATABLE :: ZPS(:),ZPSIN(:,:),ZPSOUT(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=2) :: CLPARAM
!-----------------------------------------------------------------------
#include "abor1.intfb.h"
#include "intavg.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRUNC_READ',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NVA3D=>CVA_DATA%NVA3D,NVA2D=>CVA_DATA%NVA2D,&
     & NFLEVTR=>JB_STRUCT%CONFIG%NFLEVTR, NFLEVG=>YDDIMV%NFLEVG)
!-----------------------------------------------------------------------
! NS3D   : number of 3D fields in spectral space
! NVA3D  : Total number of 3D fields in the control vector.
!-----------------------------------------------------------------------
!* Allocation
ALLOCATE(ITRUNC0(NVA3D*NFLEVTR+1))
ALLOCATE(ITRUNC(NFLEVTR,NVA3D))
ALLOCATE(ZPS(NFLEVTR))
ALLOCATE(ZPSIN(NFLEVTR,NVA3D))
ALLOCATE(ZPSOUT(NFLEVG))

!* Initialization at a non-stupid truncation
ITRUNC=42_JPRB
ITRUNC_PS=42_JPRB

IF ((MYPROC==IOMASTER).OR.(.NOT.LECMWF)) THEN
   !* Read truncation file
   WRITE(NULOUT,*) 'Read truncation file: '//TRIM(CDFILE)
   OPEN(UNIT=60,FILE=TRIM(CDFILE),FORM='FORMATTED',ACCESS='SEQUENTIAL',STATUS='OLD')
   ! Try to read as many fields as NVA3D*NFLEVTR+NVA2D
   DO IFIELD=1,NVA3D*NFLEVTR+NVA2D
      READ(60,'(A,I10)',IOSTAT=IOSTATUS) CLPARAM,ITRUNC0(IFIELD)
      IF (IOSTATUS/=0) THEN
         WRITE(NULOUT,*) 'WARNING:: PROBLEM IN I/O WITH FILE ',TRIM(CDFILE)
         CALL ABOR1('BAD FILE IO IN TRUNC_READ')
      ELSE
         WRITE(NULOUT,*) 'CLPARAM=',CLPARAM,' trunc=',ITRUNC0(IFIELD)
      ENDIF
   ENDDO
   CLOSE(60)
   
   !* Fill array (ym:: should be updated by matching strings,
   !* so that variables could be read in any order...)
   IEND=0
   DO IVAR=1,NVA3D+NVA2D
      ! This is a loose test that we have a 3D variable
      IF (JB_STRUCT%SPJB_VARS_INFO(IVAR)%L_IN_SPA3 .OR. &
           & JB_STRUCT%SPJB_VARS_INFO(IVAR)%L_IN_SPGFL .OR. &
           & JB_STRUCT%SPJB_VARS_INFO(IVAR)%L_IN_GPGFL) THEN
         IPTJB = JB_STRUCT%SPJB_VARS_INFO(IVAR)%IPTJB
         ISTART=IEND+1
         IEND=ISTART+NFLEVTR-1
         ITRUNC(1:NFLEVTR,IPTJB)=ITRUNC0(ISTART:IEND) 
      ENDIF
   ENDDO
   ! Directly fill LNSP as last variable in 2D variables
   ITRUNC_PS=ITRUNC0(NVA3D*NFLEVTR+NVA2D)
   
   !* Vertical interpolation of the truncation profiles
   IF (NFLEVTR/=NFLEVG) THEN    
      WRITE(NULOUT,*) 'Vertical interpolation of the truncation profiles'
      !* Read pressure from file
      OPEN(UNIT=60,FILE='std_pressure_L60',FORM='FORMATTED',ACCESS='SEQUENTIAL',STATUS='OLD')
      DO ILEV=1,NFLEVTR
         READ(60,*,IOSTAT=IOSTATUS) ZPS(ILEV)
         IF (IOSTATUS/=0) THEN
            WRITE(NULOUT,*) 'WARNING:: PROBLEM IN I/O WITH FILE std_pressure_L60'
            CALL ABOR1('BAD FILE IO IN TRUNC_READ')
         ENDIF
      ENDDO
      CLOSE(60)    
      DO IVAR=1,NVA3D
         ZPSIN(:,IVAR)=ZPS
      ENDDO

      !* Compute standard pressure
      ZPREF=101325._JPRB
      ZPSOUT=0.0_JPRB
      DO ILEV=1,NFLEVG
         ZPSOUT(ILEV)=YRVAB%VAH(ILEV)+YRVAB%VBH(ILEV)*ZPREF
      ENDDO

      !* Vertical interpolation
      CALL INTAVG(ZPSIN,REAL(ITRUNC,JPRB),NFLEVTR, &
        &   NFLEVTR,NVA3D,NFLEVG,ZPSOUT,PTRUNC3(:,1:NVA3D))
   ELSE
      PTRUNC3(:,1:NVA3D) = REAL(ITRUNC,JPRB)
   ENDIF
   PTRUNC2(1) = REAL(ITRUNC_PS,JPRB)
ENDIF

!* For reproductibility with the previous version (but not very useful)
PTRUNC3=REAL(NINT(PTRUNC3,JPIM),JPRB)
PTRUNC2=REAL(NINT(PTRUNC2,JPIM),JPRB)

!* Memory release
DEALLOCATE(ITRUNC0)
DEALLOCATE(ITRUNC)
DEALLOCATE(ZPS)
DEALLOCATE(ZPSIN)
DEALLOCATE(ZPSOUT)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRUNC_READ',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE TRUNC_READ

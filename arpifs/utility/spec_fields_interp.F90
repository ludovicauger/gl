SUBROUTINE SPEC_FIELDS_INTERP(YDGEOMETRY_IN,YDGEOMETRY_OUT,YDSPEC_IN,YDSPEC_OUT)

!**** *SPEC_FIELDS_INTERP* - simple spectral interpolator

!     Purpose. "Interpolate" from low to high resolution by filling the
!     --------  rest of the spectrum with zeros or from high to low by truncating spectrum
!               Works on distributed spectral fields

!**   Interface.
!     ----------
!        *CALL* *SPEC_FIELDS_INTERP(.....)*

!        Explicit arguments : YDGEOMETRY_IN  -  geometry of input
!        -------------------- YDGEOMETRY_OUT -  geometry of output
!                             YDSPEC_IN      -  spectral input fields
!                             YDSPEC_OUT     -  spectral output fields
!                             

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M.Hamrud  *ECMWF* (adapted from COPY_SPA2SPEC written by Yannick Tremolet)

!     Modifications.
!     --------------
!        Original : 2017-01-08


USE PARKIND1            ,ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD
USE YOMCT0             , ONLY : LELAM

IMPLICIT NONE

TYPE(GEOMETRY),INTENT(IN)    :: YDGEOMETRY_IN
TYPE(GEOMETRY),INTENT(IN)    :: YDGEOMETRY_OUT
TYPE(SPECTRAL_FIELD),INTENT(IN)     :: YDSPEC_IN
TYPE(SPECTRAL_FIELD),INTENT(OUT)    :: YDSPEC_OUT


INTEGER(KIND=JPIM) :: JF,JM,IM,I_LEN,JS1,JS2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('SPEC_FIELDS_INTERP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM_IN=>YDGEOMETRY_IN%YRDIM,YDDIM_OUT=>YDGEOMETRY_OUT%YRDIM,&
 & YDLAP_IN=>YDGEOMETRY_IN%YRLAP,YDLAP_OUT=>YDGEOMETRY_OUT%YRLAP,&
 & YDDIMV_IN=>YDGEOMETRY_IN%YRDIMV,YDDIMV_OUT=>YDGEOMETRY_OUT%YRDIMV)
ASSOCIATE(NSMAX_IN=>YDDIM_IN%NSMAX,NSMAX_OUT=>YDDIM_OUT%NSMAX,NUMP_IN=>YDDIM_IN%NUMP,NUMP_OUT=>YDDIM_OUT%NUMP,&
 & MYMS_IN=>YDLAP_IN%MYMS, MYMS_OUT=>YDLAP_OUT%MYMS,NASM0_IN=>YDLAP_IN%NASM0,NASM0_OUT=>YDLAP_OUT%NASM0,&
 & NFLEVL_IN=>YDDIMV_IN%NFLEVL,NFLEVL_OUT=>YDDIMV_OUT%NFLEVL)
!-----------------------------------------------------------------------------

IF(LELAM) CALL ABOR1('SPEC_FIELDS_INTERP - LELAM NOT DONE YET')

!Check that spectral distrubion is the same

DO JM=1, MIN(NUMP_IN,NUMP_OUT)
  IF(MYMS_IN(JM) /= MYMS_OUT(JM)) CALL ABOR1('SPEC_FIELDS_INTERP - MYMS_IN(JM) /= MYMS_OUT(JM)')
ENDDO
IF(NFLEVL_IN /= NFLEVL_OUT)  CALL ABOR1('SPEC_FIELDS_INTERP - NFLEVL_IN /= NFLEVL_OUT')

WRITE(0,*) 'NSMAX_IN,NSMAX_OUT,NUMP_IN,NUMP_OUT,size(NASM0_OUT),size(NASM0_IN)',NSMAX_IN,NSMAX_OUT,NUMP_IN,NUMP_OUT, &
& SIZE(NASM0_OUT),SIZE(NASM0_IN),SIZE(YDSPEC_OUT%SP3D),SIZE(YDSPEC_IN%SP3D)
IF(NSMAX_IN >= NSMAX_OUT ) THEN ! Truncate
  DO JF=1,YDSPEC_OUT%NS3D
    DO JM=1,NUMP_OUT
      IM=MYMS_IN(JM)
      I_LEN=2*(NSMAX_OUT-IM+1)-1
      JS1=NASM0_OUT(IM)
      JS2=NASM0_IN(IM)
      WRITE(0,*) 'jf,jm,im,i_len,js1,js2 ',jf,jm,im,i_len,js1,js2
      YDSPEC_OUT%SP3D(:,JS1:JS1+I_LEN,JF) = YDSPEC_IN%SP3D(:,JS2:JS2+I_LEN,JF)
    ENDDO
  ENDDO
  DO JF=1,YDSPEC_OUT%NS2D
    DO JM=1,NUMP_OUT
      IM=MYMS_IN(JM)
      I_LEN=2*(NSMAX_OUT-IM+1)-1
      JS1=NASM0_OUT(IM)
      JS2=NASM0_IN(IM)
      YDSPEC_OUT%SP2D(JS1:JS1+I_LEN,JF) = YDSPEC_IN%SP2D(JS2:JS2+I_LEN,JF)
    ENDDO
  ENDDO
ELSE ! Pad with zeros
  YDSPEC_OUT%SP2D = 0.0_JPRB
  YDSPEC_OUT%SP3D = 0.0_JPRB
  DO JF=1,YDSPEC_OUT%NS3D
    DO JM=1,NUMP_IN
      IM=MYMS_IN(JM)
      I_LEN=2*(NSMAX_IN-IM+1)-1
      JS1=NASM0_OUT(IM)
      JS2=NASM0_IN(IM)
      YDSPEC_OUT%SP3D(:,JS1:JS1+I_LEN,JF) = YDSPEC_IN%SP3D(:,JS2:JS2+I_LEN,JF)
    ENDDO
  ENDDO
  DO JF=1,YDSPEC_OUT%NS2D
    DO JM=1,NUMP_IN
      IM=MYMS_IN(JM)
      I_LEN=2*(NSMAX_IN-IM+1)-1
      JS1=NASM0_OUT(IM)
      JS2=NASM0_IN(IM)
      YDSPEC_OUT%SP2D(JS1:JS1+I_LEN,JF) = YDSPEC_IN%SP2D(JS2:JS2+I_LEN,JF)
    ENDDO
  ENDDO
ENDIF

!-----------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPEC_FIELDS_INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC_FIELDS_INTERP

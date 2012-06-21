      SUBROUTINE SUALCTV

!**** *SUALCTV* - ROUTINE TO ALLOCATE SPACE FOR CONTROL VARIABLE
!                 AND INITIALISE IT.

!     Purpose.
!     --------
!           Initialize what is the control variable and allocate
!        space for arrays depending on the size of the control variable.

!**   Interface.
!     ----------
!        *CALL* *SUALCTV

!        Explicit arguments : None
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCVA
!        COMMON POMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    ALLOCA of the Memory Manager
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        D. VASILJEVIC AND J. PAILLEUX  *ECMWF*

!     Modifications.
!     --------------
!        Original  90-06-20
!     D.Vasiljevic 90-11-20
!     P.Gauthier   91-01-25 : Allocation for Kalman filter
!     W.Heckley    91-02-20
!     W.Heckley    91-10-10
!     F.Bouttier   92-09-29 : Kalman cleanup
!     L.Labbe      93-04-13 : Orography as control variable
!     R.EL Khatib  93-04-02 : Set-up defaults controled by LECMWF
!     L.Isaksen    95-06-06 : Reordering of spectral arrays
!     F.Bouttier   96-01-15 : Remove VATRA from variational jobs
!     L.Isaksen    96-02-20 : Message Passing option added
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     M.Hamrud     97-10-12 : Changed NVA3D to not depend on level
!     M.Hamrud     98-01-10 : VAZX etc. distributed vectors
!     M.Siroka     97-11-02 : Folloving PLM - mods for LELAM
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFD2D    ,NSMAX    ,
     &            NS3D     ,NS2D     ,NSEFRE
      USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,LCANARI  ,LALLOPR  ,
     &                      LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCVA   , ONLY : NVATRU   ,NVAFIE   ,NVAFRE   ,NVADIM   ,
     &            NOBPAC   ,NVA3D    ,NVA2D    ,VAZX     ,VAZG     ,
     &            RCOVK    ,VKAH     ,VKAR     ,VKAZ     ,VKWEI    ,
     &            SCALP    ,SCALPSQRT,WORK_CVS ,VBZX     ,VBZG     ,
     &            SCALP_DV ,SCALPSQRT_DV 
      USE YOM_DISTRIBUTED_VECTORS
      USE YEMCVA   , ONLY : NVA1D

      IMPLICIT LOGICAL(L)
#include "namcva.h"
!      -----------------------------------------------------------------

!*       1.    Allocate space.
!              ---------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      IF (LLP) WRITE(NULOUT,'('' SUALCTV PRINTOUTS '')')
      ALLOCATE(NVA3D(NS3D))
      IF(LLP)WRITE(IU,9) 'NVA3D    ',SIZE(NVA3D    ),SHAPE(NVA3D    )
      ALLOCATE(NVA2D(NS2D))
      IF(LLP)WRITE(IU,9) 'NVA2D    ',SIZE(NVA2D    ),SHAPE(NVA2D    )
      IF (LELAM) THEN
        ALLOCATE(NVA1D(2,NFLEVG))
        WRITE(NULOUT,9) 'NVA1D    ',SIZE(NVA1D    ),SHAPE(NVA1D    )
      ENDIF
!     ------------------------------------------------------------------

!*       2.    Set default values.
!              -------------------


!        2.1 Set implicit default values

      NVATRU  = NSMAX
      NOBPAC  = 1


!        2.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
      ELSE
      ENDIF

!        2.3   READ NAMELIST.
      CALL POSNAM(NULNAM,'NAMCVA')
      READ(NULNAM,NAMCVA)
      IF(NVATRU.GT.NSMAX) NVATRU = NSMAX

      IF(NCONF/100.EQ.0.OR.NCONF/100.EQ.2.OR.NCONF/100.EQ.9)THEN
        IV=0
      ELSE
        IV=1
      ENDIF
!       Vorticity, divergence + thermodynamic variables
      DO JFIE=1,2+NFTHER
        NVA3D(JFIE)=IV
      ENDDO
!       Any passive fields will not be part of the control varaiable
      DO JFIE=2+NFTHER+1,NS3D
        NVA3D(JFIE)=0
      ENDDO
      DO JFIE=1,NS2D
        NVA2D(JFIE)=IV
      ENDDO
      IF (LELAM) THEN
        DO JFIE=1,2
          DO JLEV=1,NFLEVG
            NVA1D(JFIE,JLEV)=IV
          ENDDO
        ENDDO
      ENDIF
      IF(NCONF.EQ.121.OR.NCONF.EQ.122.OR.NCONF.EQ.123.OR.
     &   NCONF.EQ.321.OR.NCONF.EQ.322.OR.NCONF.EQ.323.OR.
     &   NCONF.EQ.421.OR.NCONF.EQ.422.OR.NCONF.EQ.423.OR.
     &   NCONF.EQ.521.OR.NCONF.EQ.522.OR.NCONF.EQ.523.OR.
     &   NCONF.EQ.621.OR.NCONF.EQ.622.OR.NCONF.EQ.623.OR.
     &   NCONF.EQ.821)THEN
        IF(.NOT.LOROCTV)THEN
          DO JFIE=NFD2D+1,NS2D
            NVA2D(JFIE)=0
          ENDDO
        ENDIF
      ENDIF
      IF(NCONF.EQ.122.OR.NCONF.EQ.322.OR.NCONF.EQ.422
     &               .OR.NCONF.EQ.522.OR.NCONF.EQ.622)THEN
        NVA3D(2)=0
        NVA2D(1)=0
      ENDIF
      IF(NCONF.EQ.123.OR.NCONF.EQ.323.OR.NCONF.EQ.423
     &               .OR.NCONF.EQ.523.OR.NCONF.EQ.623)THEN
        NVA3D(1)=0
      ENDIF
      IF(NCONF.EQ.101.OR.NCONF.EQ.301.OR.NCONF.EQ.401
     &               .OR.NCONF.EQ.501.OR.NCONF.EQ.601
     &               .OR.NCONF.EQ.131.OR.NCONF.EQ.151
     &               .OR.NCONF.EQ.801.OR.NCONF.EQ.351) THEN
        DO JFIE=NFD2D+1,NS2D
          NVA2D(JFIE)=0
        ENDDO
      ENDIF

      NVAFIE=0
      DO JFIE=1,NS3D
        NVAFIE=NVAFIE+NVA3D(JFIE)*NFLEVG
      ENDDO
      DO JFIE=1,NS2D
        NVAFIE=NVAFIE+NVA2D(JFIE)
      ENDDO

      IF (.NOT.LELAM) THEN
        NVAFRE=(NVATRU+1)*(NVATRU+1)
!DP
        IF (LCANARI) THEN
          NVADIM=MAX(NVAFIE*NVAFRE,0)
        ELSE
          NVADIM=MAX(NVAFIE*NVAFRE,1)
        ENDIF
!DP
      ELSE
        ZVAFIE=0.
        DO JV=1,2
          DO JL=1,NFLEVG
            ZVAFIE=ZVAFIE+NVA1D(JV,JL)
          ENDDO
        ENDDO

        NVAFRE=NSEFRE
        NVADIM=NVAFIE*NVAFRE+ZVAFIE
      ENDIF
!      -----------------------------------------------------------

!*       3.    Allocate space.
!              ---------------

      CALL ALLOCATE_VECTOR(VAZX,NVADIM)
      IF(LLP)WRITE(IU,9) 'VAZX     ',
     & SIZE(VAZX%local     ),SHAPE(VAZX%local     )
      CALL ALLOCATE_VECTOR(VAZG,NVADIM)
      IF(LLP)WRITE(IU,9) 'VAZG     ',
     & SIZE(VAZG%local     ),SHAPE(VAZG%local     )
      CALL ALLOCATE_VECTOR(SCALP_DV,NVADIM)
      IF(LLP)WRITE(IU,9) 'SCALP_DV  ',
     & SIZE(SCALP_DV%local    ),SHAPE(SCALP_DV%local    )
      CALL ALLOCATE_VECTOR(SCALPSQRT_DV,NVADIM)
      IF(LLP)WRITE(IU,9) 'SCALPSQRT_DV',
     & SIZE(SCALPSQRT_DV%local),SHAPE(SCALPSQRT_DV%local)
      ALLOCATE(SCALP(NVADIM))
      IF(LLP)WRITE(IU,9) 'SCALP     ',SIZE(SCALP),SHAPE(SCALP)
      ALLOCATE(SCALPSQRT(NVADIM))
      IF(LLP)WRITE(IU,9) 'SCALPSQRT',SIZE(SCALPSQRT),SHAPE(SCALPSQRT)
      CALL ALLOCATE_VECTOR(WORK_CVS,NVADIM)
      IF(LLP)WRITE(IU,9) 'WORK_CVS',
     & SIZE(WORK_CVS%local),SHAPE(WORK_CVS%local)
      IF(NCONF/100.EQ.3.AND.NCONF.NE.351)THEN
        ALLOCATE(VBZX(NVADIM))
        IF(LLP)WRITE(IU,9) 'VBZX     ',SIZE(VBZX     ),SHAPE(VBZX     )
        ALLOCATE(VBZG(NVADIM))
        IF(LLP)WRITE(IU,9) 'VBZG     ',SIZE(VBZG     ),SHAPE(VBZG     )
        ALLOCATE(RCOVK(NVADIM,NVADIM))
        IF(LLP)WRITE(IU,9) 'RCOVK    ',SIZE(RCOVK    ),SHAPE(RCOVK    )
        ALLOCATE(VKWEI(NVADIM,NOBPAC))
        IF(LLP)WRITE(IU,9) 'VKWEI    ',SIZE(VKWEI    ),SHAPE(VKWEI    )
        ALLOCATE(VKAH(NOBPAC,NVADIM))
        IF(LLP)WRITE(IU,9) 'VKAH     ',SIZE(VKAH     ),SHAPE(VKAH     )
        ALLOCATE(VKAR(NOBPAC,NOBPAC))
        IF(LLP)WRITE(IU,9) 'VKAR     ',SIZE(VKAR     ),SHAPE(VKAR     )
        ALLOCATE(VKAZ(NOBPAC))
        IF(LLP)WRITE(IU,9) 'VKAZ     ',SIZE(VKAZ     ),SHAPE(VKAZ     )
      ENDIF
!      -----------------------------------------------------------

!*       4.    PRINTS.
!              -------

      WRITE(UNIT=NULOUT,FMT='('' DEFINITION OF THE CONTROL VARIABLE'')')
      IF (NPRINTLEV.GE.1) THEN
        DO JVAR=1,NS3D
          WRITE(UNIT=NULOUT,FMT='('' 3D, JVAR= '',I3,4X,I3)')
     &     JVAR,NVA3D(JVAR)
        ENDDO
        DO JVAR=1,NS2D
          WRITE(UNIT=NULOUT,FMT='('' 2D, JVAR= '',I3,4X,I3)')
     &     JVAR,NVA2D(JVAR)
        ENDDO
        IF (LELAM) THEN
          DO JVAR=1,2
            WRITE(UNIT=NULOUT,FMT='('' 1D, JVAR= '',I3,2X,35I3)')
     &       JVAR,(NVA1D(JVAR,JLEV),JLEV=1,NFLEVG)
          ENDDO
        ENDIF
      ENDIF
      WRITE(UNIT=NULOUT,FMT='('' NVATRU = '',I6,'' NVAFIE = '',I6
     &                       ,'' NVAFRE = '',I6,'' NVADIM = '',I6
     &                       ,'' NOBPAC = '',I6)')
     & NVATRU,NVAFIE,NVAFRE,NVADIM,NOBPAC

!      -----------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUALCTV


      SUBROUTINE LTPOLE(LDDERR,KM,PIA,POLE0,POLE1,POLE2)

!**** *LTPOLE* - Legendre transform for poles

!     Purpose.
!     --------
!        Transform from spectral space to Fourier space for the poles.
!        Also compute east-west derivatives
!        of u,v,thermodynamic, passiv scalar varaibles and surface
!        pressure.

!**   Interface.
!     ----------
!        CALL LTPOLE(LDDERR,KM,PIA,POLE0,POLE1,POLE2)

!        Explicit arguments :  LDDERR - derivatives requested or not
!        --------------------  KM - zonal wavenumber
!                              PIA - spectral fields
!                              for zonal wavenumber KM
!                              POLE0 - values for zonal vawenumber 0
!                              POLE1 - values for zonal vawenumber 1
!                              POLE2 - values for zonal vawenumber 2

!        NLEI2=2*NFLEV+2*NFLEV+2*NFLEV+2*NFLEV+2+2*NFLEV*NFPASS+2*NFLEV*NFTHER+
!               vor     div      u        v    ps    p.s.v      thermodynamic

!                                              2+2*NFLEV*NFPASS+2*NFLEV*NFTHER
!                           derivatives/theta: ps    p.s.v      thermodynamic



!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.   LTPOLS - computations for scalars
!     ----------   LTPOLV - computations for vectors

!     Reference.
!     ----------
!        Note de travail "ARPEGE" No 22 p 9
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFTHER   ,NFPASS   ,NLEI1    ,
     &            NLEI2    ,LVOR     ,LGRAQ    ,LADER    ,LUVDER

      IMPLICIT LOGICAL (L)
      REAL PIA(NLEI1,NLEI2)
      REAL POLE0(2*NFLEV*(4+NFTHER+NFPASS)+2,2)
      REAL POLE1(4*NFLEV*(1+NFTHER+NFPASS)+4,2)
      REAL POLE2(4*NFLEV                    ,2)

!     ------------------------------------------------------------------

!*       1.    BASIC FIELDS.
!              --------------



!     ------------------------------------------------------------------

!*       2.    SCALAR FIELDS
!              -------------
      IFLD=NFLEV
      IF(KM.EQ.0) THEN

!*       2.1      VORTICITY
        IF(LVOR.AND.LADER.AND.LDDERR) THEN
          IVOR=1
          CALL LTPOLS(IFLD,1,PIA(1,IVOR),POLE0(IVOR,1),POLE0(IVOR,2))
        ENDIF

!*       2.2      DIVERGENCE
        IF(LADER.AND.LDDERR) THEN
          IDIV=2*NFLEV+1
          CALL LTPOLS(IFLD,1,PIA(1,IDIV),POLE0(IDIV,1),POLE0(IDIV,2))
        ENDIF

!*       2.3      THERMODYNAMIC VARIABLES

        DO JV=1,NFTHER
          IA=4*NFLEV*2+2+NFPASS*2*NFLEV+(JV-1)*2*NFLEV+1
          CALL LTPOLS(IFLD,1,PIA(1,IA),POLE0(IA,1),POLE0(IA,2))
        ENDDO

!*       2.4      PASSIVE SCALARS.

        DO JV=1,NFPASS
          IA=4*NFLEV*2+2+(JV-1)*2*NFLEV+1
          CALL LTPOLS(IFLD,1,PIA(1,IA),POLE0(IA,1),POLE0(IA,2))
        ENDDO

!*       2.5      SURFACE PRESSURE

        IA=8*NFLEV+1
        CALL LTPOLS(1,1,PIA(1,IA),POLE0(IA,1),POLE0(IA,2))
      ENDIF

!     ------------------------------------------------------------------

!*       3.    VECTOR FIELDS
!              -------------

!*       3.1      U AND V
      IF(KM.EQ.1) THEN
        IVOR=1
        IDIV=2*NFLEV+1
        IU=1
        IV=2*NFLEV+1
        CALL LTPOLV(IFLD,1,PIA(1,IVOR),PIA(1,IDIV),POLE1(IU,1),
     &   POLE1(IU,2),POLE1(IV,1),POLE1(IV,2))
      ENDIF

!*       3.2      U AND V - EAST-WEST DERIVATIVE
      IF(LUVDER.AND.LDDERR) THEN
        IF(KM.EQ.0) THEN
          IVOR=1
          IDIV=2*NFLEV+1
          IU=4*NFLEV+1
          IV=6*NFLEV+1
          CALL LTPOLV(IFLD,KM,PIA(1,IVOR),PIA(1,IDIV),POLE0(IU,1),
     &     POLE0(IU,2),POLE0(IV,1),POLE0(IV,2))
        ENDIF
        IF(KM.EQ.2) THEN
          IVOR=1
          IDIV=2*NFLEV+1
          IU=1
          IV=2*NFLEV+1
          CALL LTPOLV(IFLD,1,PIA(1,IVOR),PIA(1,IDIV),POLE2(IU,1),
     &     POLE2(IU,2),POLE2(IV,1),POLE2(IV,2))
        ENDIF
      ENDIF

!*       3.3      THERMODYNAMIC VARIABLES -  EAST-WEST DERIVATIVE
      IF(KM.EQ.1) THEN
        IF(LADER.AND.LDDERR) THEN
          IF(LGRAQ) THEN
            IFTHER=NFTHER
          ELSE
            IFTHER=MIN(1,NFTHER)
          ENDIF
          DO JV=1,IFTHER
            IAI=4*NFLEV*2+2+NFPASS*2*NFLEV+(JV-1)*2*NFLEV+1
            IAO=2*NFLEV*2+2+NFPASS*2*NFLEV+(JV-1)*2*NFLEV+1
            CALL LTPOLS(IFLD,2,PIA(1,IAI),POLE1(IAO,1),POLE1(IAO,2))
          ENDDO

!*       3.4      PASSIV SCALAR VARIABLES -  EAST-WEST DERIVATIVE
          DO JV=1,NFPASS
            IAI=4*NFLEV*2+2+(JV-1)*2*NFLEV+1
            IAO=2*NFLEV*2+2+(JV-1)*2*NFLEV+1
            CALL LTPOLS(IFLD,2,PIA(1,IAI),POLE1(IAO,1),POLE1(IAO,2))
          ENDDO

!*       3.5      SURFACE PRESSURE -  EAST-WEST DERIVATIVE

          IAI=8*NFLEV+1
          IAO=4*NFLEV+1
          CALL LTPOLS(1,2,PIA(1,IAI),POLE1(IAO,1),POLE1(IAO,2))

!*       3.6      THERMODYNAMIC VARIABLES -  NORTH-SOUTH DERIVATIVE
          DO JV=1,IFTHER
            IAI=4*NFLEV*2+2+NFPASS*2*NFLEV+(JV-1)*2*NFLEV+1
            IAO=2*NFLEV*2+4+4*NFLEV*NFPASS+2*NFLEV*NFTHER+
     &          2*NFLEV*(JV-1)+1
            CALL LTPOLS(IFLD,3,PIA(1,IAI),POLE1(IAO,1),POLE1(IAO,2))
          ENDDO

!*       3.7      PASSIV SCALAR VARIABLES -  NORTH-SOUTH DERIVATIVE
          DO JV=1,NFPASS
            IAI=4*NFLEV*2+2+(JV-1)*2*NFLEV+1
            IAO=2*NFLEV*2+4+2*NFLEV*NFPASS+2*NFLEV*NFTHER+
     &          2*NFLEV*(JV-1)+1
            CALL LTPOLS(IFLD,3,PIA(1,IAI),POLE1(IAO,1),POLE1(IAO,2))
          ENDDO

!*       3.8      SURFACE PRESSURE -  NORTH-SOUTH DERIVATIVE

          IAI=8*NFLEV+1
          IAO=4*NFLEV+2+2*NFLEV*NFPASS+2*NFLEV*NFTHER+1
          CALL LTPOLS(1,3,PIA(1,IAI),POLE1(IAO,1),POLE1(IAO,2))
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTPOLE

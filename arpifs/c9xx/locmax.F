      SUBROUTINE LOCMAX (KLAT,KLON,KPOCP,PREL,PMAX)

!     PURPOSE.
!     --------

!       This routine calculates the occurrence of a local maximum in a field

!**   INTERFACE.
!     ----------

!     CALL LOCMAX (KLAT,KLON,KPOCP,PREL,PMAX)
!        KLAT  = number of latitudes
!        KLON  = number of longitudes
!        KPOCP = latitude of the polar caps
!        PREL  = input field
!        PMAX  = output field : 0 if not a maximum
!                               1 if a maximum
!                               .25 if a maximum in the polar caps

!     METHOD.
!     -------

!       The value of the field is compared with the 8 surrounding values
!       In the polar caps the neighbours are lagged by 2 units instead of 1

!     EXTERNALS.
!     ----------

!        NONE.

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.


      REAL PREL(KLON,KLAT),PMAX(KLON,KLAT)

!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------


      DO JJ=1,KLAT
        IF (JJ.GT.KPOCP.AND.JJ.LE.(KLAT-KPOCP)) THEN
          IP=JJ+1
          IC=JJ
          IM=JJ-1
!DIR$ IVDEP
!OCL NOVREC
          DO JI=1,KLON
            IIP=1+MOD(JI          ,KLON)
            IIC=JI
            IIM=1+MOD(JI-2+KLON,KLON)
            IF (MAX(PREL(IIM,IM),PREL(IIC,IM),PREL(IIP,IM),
     &                PREL(IIM,IC),              PREL(IIP,IC),
     &                PREL(IIM,IP),PREL(IIC,IP),PREL(IIP,IP))
     &           .LT.               PREL(IIC,IC)) THEN
              PMAX(JI,JJ)=1.
            ELSE
              PMAX(JI,JJ)=0.
            ENDIF
          ENDDO
        ELSE
          IP=JJ+2
          IC=JJ
          IM=JJ-2
!DIR$ IVDEP
!OCL NOVREC
          DO JI=1,KLON
            IIP=1+MOD(JI+1        ,KLON)
            IIC=JI
            IIM=1+MOD(JI-3+KLON,KLON)
            IF (IP.GT.KLAT) THEN
              IPX=2*KLAT+1-IP
              IPP=1+MOD(IIP-1+KLON/2,KLON)
              IPC=1+MOD(IIC-1+KLON/2,KLON)
              IPM=1+MOD(IIM-1+KLON/2,KLON)
            ELSE
              IPX=IP
              IPP=IIP
              IPC=IIC
              IPM=IIM
            ENDIF
            IF (IM.LT.1) THEN
              IMX=1-IM
              IMP=1+MOD(IIP-1+KLON/2,KLON)
              IMC=1+MOD(IIC-1+KLON/2,KLON)
              IMM=1+MOD(IIM-1+KLON/2,KLON)
            ELSE
              IMX=IM
              IMP=IIP
              IMC=IIC
              IMM=IIM
            ENDIF
            IF (MAX(PREL(IMM,IMX),PREL(IMC,IMX),PREL(IMP,IMX),
     &                PREL(IIM,IC ),               PREL(IIP,IC ),
     &                PREL(IPM,IPX),PREL(IPC,IPX),PREL(IPP,IPX))
     &           .LT.                PREL(IIC,IC )) THEN
              PMAX(JI,JJ)=0.25
            ELSE
              PMAX(JI,JJ)=0.
            ENDIF
          ENDDO
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE LOCMAX



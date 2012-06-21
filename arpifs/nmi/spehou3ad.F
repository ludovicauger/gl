      SUBROUTINE SPEHOU3AD(PVORI,PDIVI,PHGTI,PFO,KVMO,KM)


      USE YOMCT0   , ONLY : LIOHOU
      USE YOMDIM   , ONLY : NCMAX    ,NXMAX
      USE YOMIOS   , ONLY : NIOSPH
      USE YOMSPHB  , ONLY : SPHBUF   ,NSTASPHB

#ifdef DOC
!**** *SPEHOU3AD* - ROUTINE TO TRANSFORM FROM "STANDARD SPACE" TO
!                 HOUGH SPACE.ADJOINT

!     PURPOSE.   A SET OF "STANDARD SPACE" COEFFICIENTS IS USED
!     --------   TO CREATE THE CORRESPONDING SET OF FIELDS IN HOUGH
!                SPACE.

!**   INTERFACE.
!     ----------
!        *CALL* *SPEHOU3AD(PVORI,PDIVI,PHGTI,PFO,KVMO,KM)

!        EXPLICIT ARGUMENTS :  PVORI- VORTICITY         \
!        --------------------  PDIVI- DIVERGENCE        \    - OUTPUT
!                              PHGTI- GEOPOTENTIAL      \
!                              PFO  - HOUGH COMPONENTS       - INPUT
!                              KVMO - VERTICAL MODE INDEX    - INPUT
!                              KM   - ZONAL WAVENUMBER INDEX - INPUT
!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.   THE FIELDS ARE REORDERED AND NORMALIZED. WE GO INTO NORMAL
!     -------   MODE SPACE BY MULTIPLYING BY THE MATRIX CONSISTING OF THE
!               "STANDARD SPACE" EXPRESSED IN NORMAL MODES.THIS MATRIX HAS
!               BEEN PREVIOUSLY COMPUTED BY SUMODE.

!     EXTERNALS.  REORDO3AD - REORDER AND NORMALIZE FIELDS
!     ----------  MXMAOP    - MATRIX MULTIPLY ( using SGEMMX )
!                 MIO..     - IO ROUTINES

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-NOEL THEPAUT  *METEO FRANCE EERM/CRMD*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-03-15
!        MATS  HAMRUD    : 93-02-08 : MULTITASKING, IO-SCHEME
!        LARS  ISAKSEN   : 95-01-11 : MULTITASKING MOVED TO HIGHER LEVEL
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)
      REAL PVORI(2*(NCMAX+1-KM)),PDIVI(2*(NCMAX+1-KM)),
     &     PHGTI(2*(NCMAX+1-KM))
      REAL ZVORI(2*(NCMAX+1-KM)),ZDIVI(2*(NCMAX+1-KM)),
     &     ZHGTI(2*(NCMAX+1-KM))
      REAL ZF1(6*(NXMAX+1-KM)),   PFO(6*(NXMAX+1-KM))
      REAL ZVSPH(((3*(NXMAX+1)*3*(NXMAX+1)-1)/512+1)*512)
      INTEGER LOC

      IXP=(MIN(1,KM)+1)*(NCMAX+1-KM)
      DO JJ=1,IXP
        ZHGTI(JJ) = 0.
        ZDIVI(JJ) = 0.
        ZVORI(JJ) = 0.
      ENDDO
!     ------------------------------------------------------------------

!        2.    GO INTO NORMAL MODE SPACE.


      IREC=(KVMO-1)*(NXMAX+1)+KM+1
      IORDR=3*(NXMAX-KM+1)
      IF(LIOHOU) THEN
        IBUF=LOC(ZVSPH)
        IRLEN=((IORDR*IORDR-1)/512+1)*512
        CALL MIOREAD(NIOSPH,IREC,IRLEN,IBUF,'WAIT')
        CALL MXMAOP(ZVSPH,IORDR,1,PFO,2,1,ZF1,2,1,IORDR,IORDR,2)
      ELSE
        CALL MXMAOP(SPHBUF(NSTASPHB(IREC)+1),IORDR,1,PFO,2,1,ZF1,2,1,
     &   IORDR,IORDR,2)
      ENDIF

!     ------------------------------------------------------------------

!*       1.    RE-ORDER AND NORMALIZE FIELDS.
!              ------------------------------

      CALL REORDO3AD(ZF1,ZVORI,ZDIVI,ZHGTI,KVMO,KM,1)

!     ------------------------------------------------------------------

!*       0.    EXTRACTION OF T"NXMAX" FIELDS.
!              ------------------------------

      IF (KM.EQ.0) THEN
        DO JJ=1,NXMAX+1
          PHGTI(JJ) = PHGTI(JJ) + ZHGTI(JJ)
          ZHGTI(JJ) = 0.
          PDIVI(JJ) = PDIVI(JJ) + ZDIVI(JJ)
          ZDIVI(JJ) = 0.
          PVORI(JJ) = PVORI(JJ) + ZVORI(JJ)
          ZVORI(JJ) = 0.
        ENDDO
      ELSE
        DO JJ=1,NXMAX+1-KM
          IJ=JJ+NCMAX+1-KM
          PHGTI(JJ) = PHGTI(JJ) + ZHGTI(JJ)
          ZHGTI(JJ) = 0.
          PHGTI(IJ) = PHGTI(IJ) + ZHGTI(IJ)
          ZHGTI(IJ) = 0.
          PDIVI(JJ) = PDIVI(JJ) + ZDIVI(JJ)
          ZDIVI(JJ) = 0.
          PDIVI(IJ) = PDIVI(IJ) + ZDIVI(IJ)
          ZDIVI(IJ) = 0.
          PVORI(JJ) = PVORI(JJ) + ZVORI(JJ)
          ZVORI(JJ) = 0.
          PVORI(IJ) = PVORI(IJ) + ZVORI(IJ)
          ZVORI(IJ) = 0.
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPEHOU3AD


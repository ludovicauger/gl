      SUBROUTINE DIWRSPE(KIOPROC,KNUM,KIND,KLEV,KSPEC2,PSPEC)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYPROC   ,NPTRLL   ,NBSETLEV ,
     &            NBSETSP
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,
     &            NMSMAX   ,NSEFRE
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,LELAM    ,NPRINTLEV
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *DIWRSPE*  - SEND OR RECEIVE SPECTRAL DATA (OUTPUT)

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DIWRSPE(.....)*

!        Explicit arguments :
!        --------------------
!           - KIOPROC      : number of the IO node
!           - KNUM (INPUT) : ARPEGE file number
!           - KIND (INPUT) : 0 -> SEND
!                            1 -> RECV
!           - KLEV (INPUT) : level
!           - PSPEC [INPUT (krcv=0) / OUTPUT (krcv=1)] : spectral field

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-01
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 98-03-13 VALPARAISO team

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PSPEC(KSPEC2)
      REAL ZSPTMPG(NSPEC2G)
      INTEGER ISMAX(0:NSMAX),ISNAX(0:NMSMAX)

      IF (KSPEC2.GT.NSPEC2G) THEN
        WRITE(NULOUT,*)
     &   ' ERROR IN DIWRSPE : KSPEC2=',KSPEC2,' >NSPEC2G=',NSPEC2G
        CALL ABOR1('DIWRSPE : ERROR IN DIWRSPE')
      ENDIF

      IF (KLEV.EQ.0) THEN
        IBSET=NBSETSP
        ILEVEL=1
      ELSE
        IBSET=NBSETLEV(KLEV)
        ILOCLV=KLEV-NPTRLL(NBSETLEV(KLEV))+1
        ILEVEL=KLEV
      ENDIF
      IPARAM=KNUM

      IF (LELAM) CALL ELLIPS(NSMAX,NMSMAX,ISNAX,ISMAX)

      IF (KIND.EQ.0) THEN

!     distribute field to output node

        IF (NSPEC2.GT.0) THEN
          ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
          IF(KIOPROC.NE.MYPROC)THEN
            CALL MPE_SEND(PSPEC,NSPEC2,MREALT,KIOPROC,
     &           ITAG,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1('DIWRSPE : ERROR IN MPE_SEND')
            IF (NPRINTLEV.EQ.2) THEN
              WRITE(NULOUT,*) 'DIWRSPE : send spectral field',
     &                        ' to ',KIOPROC,' with tag ',ITAG
            ENDIF
          ENDIF
        ENDIF
      ENDIF

      IF (KIND.EQ.1) THEN

!     receive spectral field

        DO JA=1,NPROCA
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)
          IF ( ILEN.GT.0 ) THEN
            ISND = (IBSET-1)*NPROCA + JA
            ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
            IF (ISND.NE.MYPROC) THEN
              CALL MPE_RECV(PSPEC(NPOSSP(JA)),ILEN,MREALT,
     &          ISND,ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
              IF (IERR.LT.0) CALL ABOR1('DIWRSPE : ERROR IN MPE_RECV')
              IF (NPRINTLEV.EQ.2) THEN
                WRITE(NULOUT,*) 'DIWRSPE : recv spectral field',
     &                          ' from ',ISENDER,' with tag ',ITAGR
              ENDIF
            ENDIF
          ENDIF
        ENDDO

!       reorder spectral field into required ARPEGE format

       IF (.NOT.LELAM) THEN

        II=0
        DO JN=0,NSMAX
          DO JM=-JN,JN
            IM=ABS(JM)
            ISP=NDIM0G(IM)+(JN-IM)*2
            IF (JM.LT.0) ISP = ISP + 1
            II = II + 1
            ZSPTMPG(II)=PSPEC(ISP)
          ENDDO
        ENDDO
       ELSE
            IND=0
            DO JN=0,NSMAX
              DO JM=0,ISMAX(JN)
              DO IFTM=0,3
                ISP=NDIM0G(JM)+4*JN+IFTM
                IND=IND+1
                ZSPTMPG(IND)=PSPEC(ISP)
              ENDDO
              ENDDO
            ENDDO
       ENDIF

        DO JSP=1,NSEFRE
          PSPEC(JSP)=ZSPTMPG(JSP)
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE DIWRSPE

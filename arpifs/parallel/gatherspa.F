      SUBROUTINE GATHERSPA(PGSPA3,PGSPA2)

!**** *GATHERSPA*  - Gather partitioned spectral arrays to global form

!     Purpose.
!     --------
!           Gather global versions of SPA3 and SPA2 arrays on each PE

!**   Interface.
!     ----------
!        *CALL* *GATHERSPA(PSPA3,PSPA2)

!        Explicit arguments :
!        --------------------
!        PGSPA3(NFLEVG,NSPEC2G,NS3D) : Global version of SPA3 (output)
!        PGSPA2(NSPEC2G,NS2D)        : Global version of SPA2 (output)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original  : 96-02-02
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVLMX ,NFLEVG   ,NSMAX    ,
     &            NSPEC2G  ,NSPEC2   ,NSPEC2MX ,NS3D     ,NS2D     ,NUMP
      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NASM0    ,NASM0G   ,MYMS
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NVALAG   ,NUMPP    ,
     &            NPTRMS   ,NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS   ,
     &            NPSURF   ,NPSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGCAIN

      IMPLICIT LOGICAL(L)
      REAL,INTENT(OUT) :: PGSPA2(NSPEC2G,NS2D)
      REAL,INTENT(OUT) :: PGSPA3(NFLEVG,NSPEC2G,NS3D)

      REAL ZSPAS((NFLEVL*NS3D+NS2D*NPSP)*NSPEC2)
      REAL ZSPAR((NFLEVLMX*NS3D+NS2D)*NSPEC2MX)
      INTEGER ISPINDX(NSPEC2MX)
!     ------------------------------------------------------------------

      ILEN=SIZE(ZSPAS)
      IBUFLEN=SIZE(ZSPAR)

!     1.    Store local SPA3 and SPA2 in a communication buffer
!           ---------------------------------------------------

      I=0
      DO JFIE=1,NS3D
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JIR=0,1
            DO JN=IM,NSMAX
              ISP=NASM0(IM)+(JN-IM)*2+JIR
              DO JLEV=1,NFLEVL
                I=I+1
                ZSPAS(I)=SPA3(JLEV,ISP,JFIE)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO

      IF (NPSP.EQ.1) THEN
        DO JFIE=1,NS2D
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JIR=0,1
              DO JN=IM,NSMAX
                I=I+1
                ISP=NASM0(IM)+(JN-IM)*2+JIR
                ZSPAS(I)=SPA2(ISP,JFIE)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!     2.    Send local spectral arrays to all PEs
!           --------------------------------------------------------
      ITAG=MTAGCAIN
      DO JROC=1,NPROC-1+NVALAG

        IF (JROC.LT.NPROC) THEN
          ISEND=MOD(MYPROC+JROC-1,NPROC)+1
          CALL MPE_SEND(ZSPAS,ILEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,
     &       IERR)
          IF (IERR.LT.0) CALL ABOR1(' GATHERSPA : ERROR IN MPE_SEND')
        ENDIF

        IF (JROC.GT.NVALAG) THEN
          IRECV=MOD(-JROC-1-NVALAG+MYPROC+NPROC,NPROC)+1
          CALL MPE_RECV(ZSPAR,IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                   ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
          IF (IERR.LT.0) CALL ABOR1(' GATHERSPA : ERROR IN MPE_RECV')

          IRECVSETA=MOD(IRECVID-1,NPROCA)+1
          IRECVSETB=(IRECVID-1)/NPROCA+1
          IRECVLEV=NUMLL(IRECVSETB)
          IRECVNUMP=NUMPP(IRECVSETA)

          ISPEC2RCV=0
          DO JMLOC=1,IRECVNUMP
            IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
            DO JIR=0,1
              DO JN=IM,NSMAX
                ISPEC2RCV=ISPEC2RCV+1
                ISPINDX(ISPEC2RCV)=NASM0G(IM)+(JN-IM)*2+JIR
              ENDDO
            ENDDO
          ENDDO
          IF (ILREC.NE.(IRECVLEV*NS3D+NS2D*NPSURF(IRECVSETB))*ISPEC2RCV)
     &      CALL ABOR1(' GATHERSPA : RECEIVED MESSAGE WRONG LENGTH')

          I=0
          DO JFIE=1,NS3D
            DO JMN=1,ISPEC2RCV
              DO JLEV=1,IRECVLEV
                ILEV=NPTRLL(IRECVSETB)-1+JLEV
                I=I+1
                PGSPA3(ILEV,ISPINDX(JMN),JFIE)=ZSPAR(I)
              ENDDO
            ENDDO
          ENDDO
          IF (NPSURF(IRECVSETB).EQ.1) THEN
            DO JFIE=1,NS2D
              DO JMN=1,ISPEC2RCV
                I=I+1
                PGSPA2(ISPINDX(JMN),JFIE)=ZSPAR(I)
              ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!     3.    Store this PEs spectral arrays in global version
!           ------------------------------------------------

      DO JFIE=1,NS3D
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JIR=0,1
              DO JN=IM,NSMAX
                ISPG=NASM0G(IM)+(JN-IM)*2+JIR
                ISP =NASM0 (IM)+(JN-IM)*2+JIR
                PGSPA3(ILEV,ISPG,JFIE)=SPA3(JLEV,ISP,JFIE)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO

      IF (NPSP.EQ.1) THEN
        DO JFIE=1,NS2D
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JIR=0,1
              DO JN=IM,NSMAX
                ISPG=NASM0G(IM)+(JN-IM)*2+JIR
                ISP =NASM0 (IM)+(JN-IM)*2+JIR
                PGSPA2(ISPG,JFIE)=SPA2(ISP,JFIE)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE GATHERSPA

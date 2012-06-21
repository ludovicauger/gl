      SUBROUTINE GATHEREIGMD(PFGEGVNS,PFGEDVNS,PFGEGVND,PFGEDVND,
     &                       PFGEGVNQ,PFGEDVNQ,PFGEGVNU,PFGEDVNU,
     &                       PFGEGVNO3,PFGEDVNO3)


!**** *GATHEREIGMD*  - Gather partitioned eigenvectors to global form

!     Purpose.
!     --------
!           Gather global versions of FGExxxx on each PE. Global
!           versions are required to perform Jb calculations.

!**   Interface.
!     ----------
!        *CALL* *GATHEREIGMD(...)

!        Explicit arguments :
!        --------------------
!        PFGExxxx        : Local Eigenvector arrays  (input)
!        LPBAL96TOT      : Jb correlation configuration control (input)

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
!        Original  : 98-01-01
!        E. Holm   : 98-03-15 Ozone included (in call only).
!        E. Holm   : 98-03-25 Ozone included in program.
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NSMAX    ,NUMP     ,LSPO3
      USE YOMCT0   , ONLY : NPRTRW
      USE YOMLAP   , ONLY : MYMS
      USE YOMMP    , ONLY : NPRCIDS  ,NUMPP    ,NPTRMS   ,NALLMS   ,
     &            MYSENDA  ,MYRECVA  ,NCOMBFLEN
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGEIGMD
      USE YOMJG    , ONLY : FGEDVNS  ,FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,
     &            FGEDVND  ,FGEGVND  ,FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 , 
     &            FGEGVNO3

      IMPLICIT LOGICAL(L)
      REAL,INTENT(IN)    :: PFGEGVNS (:,:), PFGEDVNS (:,:,:),
     &                      PFGEGVND (:,:), PFGEDVND (:,:,:),
     &                      PFGEGVNQ (:,:), PFGEDVNQ (:,:,:),
     &                      PFGEGVNU (:,:), PFGEDVNU (:,:,:),
     &                      PFGEGVNO3(:,:), PFGEDVNO3(:,:,:)
! === END OF INTERFACE BLOCK ===

      REAL,ALLOCATABLE :: ZSENDBUF(:,:), ZRECVBUF(:,:)

!     1.    Store local Eigenmodes in global arrays
!           ----------------------------------------

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        FGEGVNS(:,IM)=PFGEGVNS(:,JMLOC)
        FGEGVND(:,IM)=PFGEGVND(:,JMLOC)
        FGEGVNQ(:,IM)=PFGEGVNQ(:,JMLOC)
        FGEGVNU(:,IM)=PFGEGVNU(:,JMLOC)
        IF (LSPO3) FGEGVNO3(:,IM)=PFGEGVNO3(:,JMLOC)
        FGEDVNS(:,:,IM)=PFGEDVNS(:,:,JMLOC)
        FGEDVND(:,:,IM)=PFGEDVND(:,:,JMLOC)
        FGEDVNQ(:,:,IM)=PFGEDVNQ(:,:,JMLOC)
        FGEDVNU(:,:,IM)=PFGEDVNU(:,:,JMLOC)
        IF (LSPO3) FGEDVNO3(:,:,IM)=PFGEDVNO3(:,:,JMLOC)
      ENDDO

!     ------------------------------------------------------------------

!     2.    Fill and send local spectral arrays to all PE's in the A-set
!           ------------------------------------------------------------

      IDIMS =SIZE(PFGEGVNS,1)
      IDIMD =SIZE(PFGEGVND,1)
      IDIMQ =SIZE(PFGEGVNQ,1)
      IDIMU =SIZE(PFGEGVNU,1)
      IF (LSPO3) THEN
        IDIMO3=SIZE(PFGEGVNO3,1)
      ELSE
        IDIMO3=0
      ENDIF

      ICOMSIZE=IDIMS + IDIMD + IDIMQ + IDIMU + IDIMO3 +
     & IDIMS*IDIMS +IDIMD*IDIMD +IDIMQ*IDIMQ +IDIMU*IDIMU +IDIMO3*IDIMO3

      ISTA1=1
      IEND1=ISTA1+IDIMS-1
      ISTA2=IEND1+1
      IEND2=ISTA2+IDIMD-1
      ISTA3=IEND2+1
      IEND3=ISTA3+IDIMQ-1
      ISTA4=IEND3+1
      IEND4=ISTA4+IDIMU-1
      ISTA5=IEND4+1
      IEND5=ISTA5+IDIMO3-1
      ISTA6=IEND5+1
      IEND6=ISTA6+IDIMS*IDIMS-1
      ISTA7=IEND6+1
      IEND7=ISTA7+IDIMD*IDIMD-1
      ISTA8=IEND7+1
      IEND8=ISTA8+IDIMQ*IDIMQ-1
      ISTA9=IEND8+1
      IEND9=ISTA9+IDIMU*IDIMU-1
      ISTA10=IEND9+1
      IEND10=ISTA10+IDIMO3*IDIMO3-1

      IF (IEND10.NE.ICOMSIZE) CALL ABOR1(
     & 'GATHEREIGMD: WRONG DIMENSIONING OF COMMUNICATION BUFFER')

      ALLOCATE (ZSENDBUF(ICOMSIZE,NUMP))
      ISENDLEN=SIZE(ZSENDBUF)

      ZSENDBUF(ISTA1:IEND1,:)=PFGEGVNS(:,:)
      ZSENDBUF(ISTA2:IEND2,:)=PFGEGVND(:,:)
      ZSENDBUF(ISTA3:IEND3,:)=PFGEGVNQ(:,:)
      ZSENDBUF(ISTA4:IEND4,:)=PFGEGVNU(:,:)
      IF (LSPO3) ZSENDBUF(ISTA5:IEND5,:)=PFGEGVNO3(:,:)
      DO J2=1,IDIMS
        ISTA=ISTA6+(J2-1)*IDIMS
        ZSENDBUF(ISTA:ISTA+IDIMS-1,:)=PFGEDVNS(:,J2,:)
      ENDDO
      DO J2=1,IDIMD
        ISTA=ISTA7+(J2-1)*IDIMD
        ZSENDBUF(ISTA:ISTA+IDIMD-1,:)=PFGEDVND(:,J2,:)
      ENDDO
      DO J2=1,IDIMQ
        ISTA=ISTA8+(J2-1)*IDIMQ
        ZSENDBUF(ISTA:ISTA+IDIMQ-1,:)=PFGEDVNQ(:,J2,:)
      ENDDO
      DO J2=1,IDIMU
        ISTA=ISTA9+(J2-1)*IDIMU
        ZSENDBUF(ISTA:ISTA+IDIMU-1,:)=PFGEDVNU(:,J2,:)
      ENDDO
      DO J2=1,IDIMO3
        ISTA=ISTA10+(J2-1)*IDIMO3
        ZSENDBUF(ISTA:ISTA+IDIMO3-1,:)=PFGEDVNO3(:,J2,:)
      ENDDO

!  Receive buffer over-dimensioned due to laziness

      ALLOCATE (ZRECVBUF(ICOMSIZE,NSMAX+1))
      IBUFLEN=SIZE(ZRECVBUF)
      ITAG=MTAGEIGMD

      DO JROCA=1,NPRTRW-1

        ISEND=MYSENDA(JROCA)
        CALL MPE_SEND(ZSENDBUF,ISENDLEN,MREALT,NPRCIDS(ISEND),ITAG,
     &       0,0,0,IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHEREIGMD : ERROR IN MPE_SEND')

        IRECV=MYRECVA(JROCA)
        CALL MPE_RECV(ZRECVBUF,IBUFLEN,MREALT,NPRCIDS(IRECV),ITAG,
     &                0,0,0,ILREC,IRECVID,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHEREIGMD : ERROR IN MPE_RECV')

        CALL PE2SET(IRECVID,IRECVSETA,IB,IW,IV)
        IRECVNUMP=NUMPP(IRECVSETA)
        IF (IEND10*IRECVNUMP.NE.ILREC) CALL ABOR1(
     &   'GATHEREIGMD: WRONG AMOUNT RECEIVED ')

!OCL NOVREC
        DO JMLOC=1,IRECVNUMP
          IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
          FGEGVNS (:,IM)=ZRECVBUF(ISTA1:IEND1,JMLOC)
          FGEGVND (:,IM)=ZRECVBUF(ISTA2:IEND2,JMLOC)
          FGEGVNQ (:,IM)=ZRECVBUF(ISTA3:IEND3,JMLOC)
          FGEGVNU (:,IM)=ZRECVBUF(ISTA4:IEND4,JMLOC)
          IF (LSPO3) FGEGVNO3(:,IM)=ZRECVBUF(ISTA5:IEND5,JMLOC)
          DO J2=1,IDIMS
            ISTA=ISTA6+(J2-1)*IDIMS
            FGEDVNS(:,J2,IM)=ZRECVBUF(ISTA:ISTA+IDIMS-1,JMLOC)
          ENDDO
          DO J2=1,IDIMD
            ISTA=ISTA7+(J2-1)*IDIMD
            FGEDVND(:,J2,IM)=ZRECVBUF(ISTA:ISTA+IDIMD-1,JMLOC)
          ENDDO
          DO J2=1,IDIMQ
            ISTA=ISTA8+(J2-1)*IDIMQ
            FGEDVNQ(:,J2,IM)=ZRECVBUF(ISTA:ISTA+IDIMQ-1,JMLOC)
          ENDDO
          DO J2=1,IDIMU
            ISTA=ISTA9+(J2-1)*IDIMU
            FGEDVNU(:,J2,IM)=ZRECVBUF(ISTA:ISTA+IDIMU-1,JMLOC)
          ENDDO
          DO J2=1,IDIMO3
            ISTA=ISTA10+(J2-1)*IDIMO3
            FGEDVNO3(:,J2,IM)=ZRECVBUF(ISTA:ISTA+IDIMO3-1,JMLOC)
          ENDDO
        ENDDO
      ENDDO

      DEALLOCATE (ZSENDBUF, ZRECVBUF)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GATHEREIGMD

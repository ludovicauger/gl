      SUBROUTINE SUAERSN (KTSW,KSW)

!**** *SUAERS*   - INITIALIZE COMMON YOEAER

!     PURPOSE.
!     --------
!           INITIALIZE YOEAER, THE COMMON THAT CONTAINS THE
!           RADIATIVE CHARACTERISTICS OF THE AEROSOLS

!**   INTERFACE.
!     ----------
!              -----        -----

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOEAER

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "IFS MODEL"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-15
!        96-01-27  JJ Morcrette  Various spectral resolutions
!     ------------------------------------------------------------------

      USE YOESW    , ONLY : RTAUA     ,RPIZA    ,RCGA

!      ----------------------------------------------------------------
      REAL ZTAUA2(2,5)  ,ZPIZA2(2,5)  ,ZCGA2(2,5)
      REAL ZTAUA4(4,5)  ,ZPIZA4(4,5)  ,ZCGA4(4,5)
!      ----------------------------------------------------------------

!*       1.    SHORTWAVE COEFFICIENTS
!              ----------------------


!        1.1   TWO SPECTRAL INTERVALS


      ZTAUA2 = RESHAPE((/
     & .730719, .912819, .725059, .745405, .682188 ,
     & .730719, .912819, .725059, .745405, .682188 /)
     & ,SHAPE=(/2,5/))
      ZPIZA2 = RESHAPE((/
     & .872212, .982545, .623143, .944887, .997975 ,
     & .872212, .982545, .623143, .944887, .997975 /)
     & ,SHAPE=(/2,5/))
      ZCGA2  = RESHAPE((/
     & .647596, .739002, .580845, .662657, .624246 ,
     & .647596, .739002, .580845, .662657, .624246 /)
     & ,SHAPE=(/2,5/))

!        1.2   FOUR SPECTRAL INTERVALS


      ZTAUA4 = RESHAPE((/
     & .730719, .912819, .725059, .745405, .682188 ,
     & .730719, .912819, .725059, .745405, .682188 ,
     & .730719, .912819, .725059, .745405, .682188 ,
     & .730719, .912819, .725059, .745405, .682188 /)
     & ,SHAPE=(/4,5/))
      ZPIZA4 = RESHAPE((/
     & .872212, .982545, .623143, .944887, .997975 ,
     & .872212, .982545, .623143, .944887, .997975 ,
     & .872212, .982545, .623143, .944887, .997975 ,
     & .872212, .982545, .623143, .944887, .997975 /)
     & ,SHAPE=(/4,5/))
      ZCGA4  = RESHAPE((/
     & .647596, .739002, .580845, .662657, .624246 ,
     & .647596, .739002, .580845, .662657, .624246 ,
     & .647596, .739002, .580845, .662657, .624246 ,
     & .647596, .739002, .580845, .662657, .624246 /)
     & ,SHAPE=(/4,5/))


!      ----------------------------------------------------------------

      IF (KSW.EQ.2) THEN
        DO JNU=1,KSW
          DO JAER=1,5
            RTAUA(JNU,JAER)=ZTAUA2(JNU,JAER)
            RPIZA(JNU,JAER)=ZPIZA2(JNU,JAER)
            RCGA(JNU,JAER) =ZCGA2 (JNU,JAER)
          ENDDO
        ENDDO
      ELSEIF (KSW.EQ.4) THEN
        DO JNU=1,KSW
          DO JAER=1,5
            RTAUA(JNU,JAER)=ZTAUA4(JNU,JAER)
            RPIZA(JNU,JAER)=ZPIZA4(JNU,JAER)
            RCGA(JNU,JAER) =ZCGA4 (JNU,JAER)
          ENDDO
        ENDDO
      ELSE
        STOP 'SUAERSN: WRONG NUMBER OF SPECTRAL INTERVALS'      
      ENDIF
      PRINT *,'END OF SUAERSN'
!      ----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUAERSN

      SUBROUTINE INCLAG(P,PSHT,KNPT,KLEN1,KLEN2,KSTEP)

!**** *INCLAG*

!     PURPOSE.
!     --------

!       Calculate the deep soil evolution of a surface variable by lagging
!     and attenuation of its annual cycle.

!**   INTERFACE.
!     ----------

!     CALL INCLAG(P,PSHT,KNPT,KLEN1,KLEN2,KSTEP)

!       *P*           - Input/Output field
!       *PSHT*        - Shift (radian)
!       *KNPT*        - Number of grid points
!       *KLEN1*       - First size of the array
!       *KLEN3*       - Second size of the array
!       *KSTE2*       - Step between two consecutive months

!     METHOD.
!     -------

!       Processes a direct Fourier transform. Multiplies in spectral space.
!     Processes an inverse Fourier transform. For each coordinate J :
!     the input time series is P(J,1),P(J,KSTEP+1),....P(J,11*KSTEP+1)
!     the output time series is P(J,2),P(J,KSTEP+2),....P(J,11*KSTEP+2)

!     EXTERNALS.
!     ----------

!           NONE

!     AUTHOR.
!     -------

!         J.F. GELEYN M. DEQUE   1 FEB 91.

      REAL P(KLEN1,KLEN2)

!     ------------------------------------------------------------------
!*
!     1.  PROCESSING
!         ----------


      ZFOC0=1./6.
      ZFOC1=SQRT(3.)/12.
      ZFOC2=1./12.

      ZIFC1=6.*ZFOC1
      ZIFC2=6.*ZFOC2

      ZTC1=COS(PSHT)
      ZTS1=SIN(PSHT)
      ZTR1=EXP(-PSHT)
      ZTC2=COS(PSHT*SQRT(2.))
      ZTS2=SIN(PSHT*SQRT(2.))
      ZTR2=EXP(-PSHT*SQRT(2.))
      ZTC3=COS(PSHT*SQRT(3.))
      ZTS3=SIN(PSHT*SQRT(3.))
      ZTR3=EXP(-PSHT*SQRT(3.))
      ZTC4=COS(PSHT*2.)
      ZTS4=SIN(PSHT*2.)
      ZTR4=EXP(-PSHT*2.)
      ZTC5=COS(PSHT*SQRT(5.))
      ZTS5=SIN(PSHT*SQRT(5.))
      ZTR5=EXP(-PSHT*SQRT(5.))
      ZTC6=COS(PSHT*SQRT(6.))
      ZTR6=EXP(-PSHT*SQRT(6.))

      DO J=1,KNPT

        ZV1=P(J,1)
        ZV2=P(J,KSTEP+1)
        ZV3=P(J,2*KSTEP+1)
        ZV4=P(J,3*KSTEP+1)
        ZV5=P(J,4*KSTEP+1)
        ZV6=P(J,5*KSTEP+1)
        ZV7=P(J,6*KSTEP+1)
        ZV8=P(J,7*KSTEP+1)
        ZV9=P(J,8*KSTEP+1)
        ZV10=P(J,9*KSTEP+1)
        ZV11=P(J,10*KSTEP+1)
        ZV12=P(J,11*KSTEP+1)

        ZAC0=ZFOC0*(ZV1+ZV2+ZV3+ZV4+ZV5+ZV6+ZV7+ZV8+ZV9+ZV10+ZV11+ZV12)
        ZAC1=ZFOC0*(ZV12-ZV6)+ZFOC1*(ZV1+ZV11-ZV5-ZV7)+ZFOC2*(ZV2+ZV10
     &   -ZV4-ZV8)
        ZAC2=ZFOC0*(ZV6+ZV12-ZV3-ZV9)+ZFOC2*(ZV1+ZV5+ZV7+ZV11-ZV2-ZV4
     &   -ZV8-ZV10)
        ZAC3=ZFOC0*(ZV4+ZV8+ZV12-ZV2-ZV6-ZV10)
        ZAC4=ZFOC0*(ZV3+ZV6+ZV9+ZV12)-ZFOC2*(ZV1+ZV2+ZV4+ZV5+ZV7+ZV8
     &   +ZV10+ZV11)
        ZAC5=ZFOC0*(ZV12-ZV6)+ZFOC1*(ZV5+ZV7-ZV1-ZV11)+ZFOC2*(ZV2+ZV10
     &   -ZV4-ZV8)
        ZAC6=ZFOC0*(ZV2+ZV4+ZV6+ZV8+ZV10+ZV12-ZV1-ZV3-ZV5-ZV7-ZV9-ZV11)
        ZAS1=ZFOC0*(ZV3-ZV9)+ZFOC1*(ZV2+ZV4-ZV8-ZV10)+ZFOC2*(ZV1+ZV5
     &   -ZV7-ZV11)
        ZAS2=ZFOC1*(ZV1+ZV2+ZV7+ZV8-ZV4-ZV5-ZV10-ZV11)
        ZAS3=ZFOC0*(ZV1+ZV5+ZV9-ZV3-ZV7-ZV11)
        ZAS4=ZFOC1*(ZV1+ZV4+ZV7+ZV10-ZV2-ZV5-ZV8-ZV11)
        ZAS5=ZFOC0*(ZV3-ZV9)+ZFOC1*(ZV8+ZV10-ZV2-ZV4)+ZFOC2*(ZV1+ZV5
     &   -ZV7-ZV11)

        ZBC1=ZAC1*ZTC1-ZAS1*ZTS1
        ZBS1=ZAS1*ZTC1+ZAC1*ZTS1
        ZAC1=ZBC1*ZTR1
        ZAS1=ZBS1*ZTR1
        ZBC2=ZAC2*ZTC2-ZAS2*ZTS2
        ZBS2=ZAS2*ZTC2+ZAC2*ZTS2
        ZAC2=ZBC2*ZTR2
        ZAS2=ZBS2*ZTR2
        ZBC3=ZAC3*ZTC3-ZAS3*ZTS3
        ZBS3=ZAS3*ZTC3+ZAC3*ZTS3
        ZAC3=ZBC3*ZTR3
        ZAS3=ZBS3*ZTR3
        ZBC4=ZAC4*ZTC4-ZAS4*ZTS4
        ZBS4=ZAS4*ZTC4+ZAC4*ZTS4
        ZAC4=ZBC4*ZTR4
        ZAS4=ZBS4*ZTR4
        ZBC5=ZAC5*ZTC5-ZAS5*ZTS5
        ZBS5=ZAS5*ZTC5+ZAC5*ZTS5
        ZAC5=ZBC5*ZTR5
        ZAS5=ZBS5*ZTR5
        ZBC6=ZAC6*ZTC6
        ZAC6=ZBC6*ZTR6

        ZR1=0.5*(ZAC0-ZAC6)+ZAS3+ZIFC1*(ZAC1+ZAS2+ZAS4-ZAC5)+ZIFC2
     &   *(ZAC2+ZAS1+ZAS5-ZAC4)
        ZR2=0.5*(ZAC0+ZAC6)-ZAC3+ZIFC1*(ZAS1+ZAS2-ZAS4-ZAS5)+ZIFC2
     &   *(ZAC1+ZAC5-ZAC2-ZAC4)
        ZR3=0.5*(ZAC0-ZAC6)+ZAC4+ZAS1+ZAS5-ZAC2-ZAS3
        ZR4=0.5*(ZAC0+ZAC6)+ZAC3+ZIFC1*(ZAS1+ZAS4-ZAS2-ZAS5)-ZIFC2
     &   *(ZAC1+ZAC2+ZAC4+ZAC5)
        ZR5=0.5*(ZAC0-ZAC6)+ZAS3+ZIFC1*(ZAC5-ZAC1-ZAS2-ZAS4)+ZIFC2
     &   *(ZAC2+ZAS1+ZAS5-ZAC4)
        ZR6=0.5*(ZAC0+ZAC6)+ZAC2+ZAC4-ZAC1-ZAC3-ZAC5
        ZR7=0.5*(ZAC0-ZAC6)-ZAS3+ZIFC1*(ZAC5+ZAS2+ZAS4-ZAC1)+ZIFC2
     &   *(ZAC2-ZAC4-ZAS1-ZAS5)
        ZR8=0.5*(ZAC0+ZAC6)+ZAC3+ZIFC1*(ZAS2+ZAS5-ZAS1-ZAS4)-ZIFC2
     &   *(ZAC1+ZAC2+ZAC4+ZAC5)
        ZR9=0.5*(ZAC0-ZAC6)+ZAC4+ZAS3-ZAC2-ZAS1-ZAS5
        ZR10=0.5*(ZAC0+ZAC6)-ZAC3+ZIFC1*(ZAS4+ZAS5-ZAS1-ZAS2)+ZIFC2
     &   *(ZAC1+ZAC5-ZAC2-ZAC4)
        ZR11=0.5*(ZAC0-ZAC6)-ZAS3+ZIFC1*(ZAC1-ZAC5-ZAS2-ZAS4)+ZIFC2
     &   *(ZAC2-ZAC4-ZAS1-ZAS5)
        ZR12=0.5*(ZAC0+ZAC6)+ZAC1+ZAC2+ZAC3+ZAC4+ZAC5

        P(J,2)=ZR1
        P(J,KSTEP+2)=ZR2
        P(J,2*KSTEP+2)=ZR3
        P(J,3*KSTEP+2)=ZR4
        P(J,4*KSTEP+2)=ZR5
        P(J,5*KSTEP+2)=ZR6
        P(J,6*KSTEP+2)=ZR7
        P(J,7*KSTEP+2)=ZR8
        P(J,8*KSTEP+2)=ZR9
        P(J,9*KSTEP+2)=ZR10
        P(J,10*KSTEP+2)=ZR11
        P(J,11*KSTEP+2)=ZR12

      ENDDO

      RETURN
      END SUBROUTINE INCLAG



      SUBROUTINE SUGRIDUA(KFILE)

      USE YOMAFN   , ONLY : CNQ      ,CNW      ,CNS      ,CNCLF
      USE YOMDIM   , ONLY : LGPQ     ,LGPL     ,LGPI     ,LGPA     ,
     &            LGPO3    ,NFLEVG   ,NFGPUA   ,NDGSAL
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMCT0   , ONLY : LIOGPUA

#ifdef DOC

!**** *SUGRIDUA*  - Initialize the upper air grid-point fields from FA

!     Purpose.
!     --------
!           Initialize the upper air gridpoint fields of the model
!           from FA file.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDUA

!        Explicit arguments :  
!        ------------------

!        KFILE : an indicator for which  file is to be read         

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------


!     Author.
!     -------
!        Eric Bazile *Meteo-France*

!     Modifications.
!     --------------
!        Original : 95-01-12
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!        R. El Khatib 98-12-15 Fully rewritten
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      INTEGER, INTENT(IN) :: KFILE

!     IGPQ : pointers for gridpoint specific humidity     
!     IGPL : pointers for gridpoint liquid water     
!     IGPI : pointers for gridpoint solid water    
!     IGPA : pointers for gridpoint cloud fraction
!     IGPO3: pointers for gridpoint ozone

      REAL ZGPFIELDS(NGPTOT,NFGPUA)
      CHARACTER*4 CLGPPREF(NFGPUA)
      CHARACTER*12 CLGPSUFF(NFGPUA)
      CHARACTER*1 CLCONF
      INTEGER IGPLEV(NFGPUA)
      INTEGER ILEVS(NFLEVG)
      INTEGER IFLDPTP(NFGPUA)

!      -----------------------------------------------------------

!*       1.    SETUP DESCRIPTORS ARRAYS
!              ------------------------

!*       1.1    Set up pointers

      CLCONF='0'
      LLHFP=.FALSE.
      CALL INI2SCAN2M(CLCONF,LLHFP,IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,
     & ILT1,IIT1,IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA,IFLDSGT1)

!*       1.2    Set up descriptor

      DO JLEV=1,NFLEVG
        ILEVS(JLEV)=JLEV
      ENDDO
      IPTGP=1

!     Humidity : 
      IF (LGPQ) THEN
        IGPQ=IQT1-IGPUA+1
        CLGPPREF(IGPQ:IGPQ+NFLEVG-1)='S   '
        IGPLEV  (IGPQ:IGPQ+NFLEVG-1)=ILEVS(1:NFLEVG) 
        CLGPSUFF(IGPQ:IGPQ+NFLEVG-1)=CNQ
        IPTGP=IPTGP+NFLEVG
      ENDIF

!     Liquid water : 
      IF (LGPL) THEN
        IGPL=ILT1-IGPUA+1
        CLGPPREF(IGPL:IGPL+NFLEVG-1)='S   '
        IGPLEV  (IGPL:IGPL+NFLEVG-1)=ILEVS(1:NFLEVG) 
        CLGPSUFF(IGPL:IGPL+NFLEVG-1)=CNW
        IPTGP=IPTGP+NFLEVG
      ENDIF

!     Ice : 
      IF (LGPI) THEN
        IGPI=IIT1-IGPUA+1
        CLGPPREF(IGPI:IGPI+NFLEVG-1)='S   '
        IGPLEV  (IGPI:IGPI+NFLEVG-1)=ILEVS(1:NFLEVG) 
        CLGPSUFF(IGPI:IGPI+NFLEVG-1)=CNS
        IPTGP=IPTGP+NFLEVG
      ENDIF

!     Cloud fraction : 
      IF (LGPA) THEN
        IGPA=IAT1-IGPUA+1
        CLGPPREF(IGPA:IGPA+NFLEVG-1)='S   '
        IGPLEV  (IGPA:IGPA+NFLEVG-1)=ILEVS(1:NFLEVG) 
        CLGPSUFF(IGPA:IGPA+NFLEVG-1)=CNCLF
        IPTGP=IPTGP+NFLEVG
      ENDIF

!     Ozone : 
      IF (LGPO3) THEN
        IGPO3=IO3T1-IGPUA+1
        CLGPPREF(IGPO3:IGPO3+NFLEVG-1)='S   '
        IGPLEV  (IGPO3:IGPO3+NFLEVG-1)=ILEVS(1:NFLEVG) 
        CLGPSUFF(IGPO3:IGPO3+NFLEVG-1)='???OZONE???'
        IPTGP=IPTGP+NFLEVG
      ENDIF

      IF (IPTGP-1.NE.NFGPUA) THEN
        CALL ABOR1('SUGRIDUA : INTERNAL ERROR')
      ENDIF


!*       2.    READ AND DISTRIBUTE GRID-POINT FIELDS
!              -------------------------------------

      CALL RDPXFA(ZGPFIELDS,CLGPPREF,IGPLEV,CLGPSUFF,NFGPUA,KFILE)


!*       3.    WRITE BUFFER/WORKFILE
!              ---------------------

      DO JF=1,NFGPUA
        IFLDPTP(JF)=JF
      ENDDO
      CALL INCGPF(NFGPUA,NFGPUA,NIOGPUA,IDUM,IDUM,LIOGPUA,GPUABUF,
     & NLENGUB,NSTAGUB(NDGSAL),IFLDPTP,1,NPCKFGU,NEXPBGU,ZGPFIELDS)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDUA

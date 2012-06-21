C Common rtpara.h
C      
      REAL ANGI(JNPF), ANGA(JNPF)
      REAL TA(JPFIXL), QUP(JPFIXL-JPNXQ)
      REAL CLS(JPFIXL), CLSS, CLT, CLB
      REAL SP,ST,STA,SQ
      REAL PF(JPFIXL)
      INTEGER KNPF
C      
      INTEGER KCHAN(JPCHAN),KPROF(JPCHAN),KSAT
C      
      COMMON /RTPARAM/ KNPF, ANGI, ANGA, KCHAN, KPROF, 
     .                 TA, QUP, CLS, CLSS, CLT, CLB,
     .                 SP, ST, STA, SQ, KSAT,
     .                 PF
C     

c Library:port $RCSfile$, $Revision: 4604 $
c checked in by $Author: towil $ at $Date: 2006-07-20 16:52:54 +0200 (Thu, 20 Jul 2006) $ 
c $State$, $Locker$ 
c $Log$
c Revision 1.2  1999/03/09 10:31:31  JoseAGarcia
c Workaround for a problem of Cray precompiler
c 

C<A NAME="header"> 
      SUBROUTINE SWAB(MREC, LENGTH)
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
      INTEGER(KIND=jpim) I, LENGTH
      INTEGER(KIND=jpim) MREC(LENGTH)
      DO I = 1, LENGTH
#ifdef PREC32
         MREC(I) =
     +     IOR(           ISHFT(MREC(I), -24),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I), -16), 255),  8),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I),  -8), 255), 16),
     +         ISHFT(IAND(      MREC(I),       255), 24))))
#else
         MREC(I) =
     +     IOR(           ISHFT(MREC(I), -56),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I), -48), 255),  8),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I), -40), 255), 16),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I), -32), 255), 24),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I), -24), 255), 32),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I), -16), 255), 40),
     +     IOR(ISHFT(IAND(ISHFT(MREC(I),  -8), 255), 48),
     +         ISHFT(IAND(      MREC(I),       255), 56))))))))
#endif
      ENDDO
      END

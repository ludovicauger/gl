      integer function getvarg(clarg)
C
C     CRAY function
C
C     getvarg - Gets command-line arguments
C
C     Author : Vijay Saravane *METEO-FRANCE*
C
      character(len=*) clarg
c
c on retourne le nombre correspondant au premier
c caractere de clarg. clarg est en sortie de getopt.
      getvarg = iachar(clarg)
c
      return
      end


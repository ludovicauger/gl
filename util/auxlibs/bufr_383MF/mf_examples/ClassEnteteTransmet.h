///////////////////////////////////////////////////////////
// Titre: ClassEnteteTransmet.h                          //
// -----                                                 //
// Definition d'une class Class_EnteteTransmet permettant//
// dans une chaine de caracteres de recuperer les        //
// parametres constituant un entete de type TRANSMET:    //
//           TTAAii CCCC YYGGGG BBB                      //
//                                                       //
// Auteur:         Gilles GELY       SCEM/TTI/DEV        //
// ------                                                //
// Date:           Mai 1999                              //
// ----                                                  //
// Modifications:                                        //
// -------------                                         //
//                                                       //
///////////////////////////////////////////////////////////

#ifndef CLASSENTETETRANSMET_H
#define CLASSENTETETRANSMET_H

#define TAILLE_MIN_ENTETE 18
#define FALSE             -1

class Class_EnteteTransmet {
 
  private:
        char TTAAii[7];
        char CCCC[5];
        char YYGGGG[7];
        int  DayBult;
        int  HeuBult;
        int  MinBult;
        char BBB[4];
       
        int IdxC;
	
  public:
	Class_EnteteTransmet ();                    // constructeur
	~Class_EnteteTransmet ();                   // destructeur
	int DecEnteteTransmet (const char * );      // decodage de l'entete
        char* GetTTAAii (void) { return TTAAii; };  // acces au TTAAii
        char* GetCCCC (void)   { return CCCC; };    // acces au CCCC
        char* GetYYGGGG (void) { return YYGGGG; };  // acces a YYGGGG
        int iGetDayBult (void) { return DayBult; }; // acces au jour
        int iGetHeuBult (void) { return HeuBult; }; // acces a l'heure
        int iGetMinBult (void) { return MinBult; }; // acces aux minutes
        char* GetBBB (void)    { return BBB; };     // acces au BBB
        int iGetBBB (void) ;                        // retourne le BBB en entier
                                                    // A=1, B=2 ....
        
};
#endif

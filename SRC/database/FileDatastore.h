/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                        
// $Revision: 1.15 $
// $Date: 2007-04-05 01:15:52 $
// $Source: /usr/local/cvs/OpenSees/SRC/database/FileDatastore.h,v $
                                                                        
                                                                        
#ifndef FileDatastore_h
#define FileDatastore_h

// Written: fmk 
// Created: 10/98
//
// Description: This file contains the class definition for FileDatastore.
// FileDatastore is a concrete subclas of FE_Datastore. A FileDatastore 
// object is used in the program to store/restore the geometry and state 
// information in a domain at a particular instance in the analysis. The
// information is stored in text files.
//
// What: "@(#) FileDatastore.h, revA"

#include <FE_Datastore.h>

#include <fstream>
#include <map>
#include <string>          // Ladruno #1505
#include <unordered_map>   // Ladruno #1505
using std::fstream;
using std::map;


#define STREAM_POSITION_TYPE long long    // Ladruno #1505: int ends at 2 GB

class FEM_ObjectBroker;

typedef struct fileDatastoreOutputFile {
  fstream *theFile;
  STREAM_POSITION_TYPE fileEnd;
  int      maxDbTag;
  // Ladruno #1505, #1577
  std::string fileName;                                      // for the messages
  bool     toWrite;                                          // false: opened by a restore, never written
  STREAM_POSITION_TYPE next;                                 // where the stream stands; -1: not known
  std::unordered_map<int, STREAM_POSITION_TYPE> where;       // dbTag -> its record
} FileDatastoreOutputFile;

typedef map<int, FileDatastoreOutputFile *>      MAP_FILES;
typedef MAP_FILES::value_type                    MAP_FILES_TYPE;
typedef MAP_FILES::iterator                      MAP_FILES_ITERATOR;

typedef struct intData{
  int *dbTag;
  int *data;     
} IntData;


typedef struct doubleData{
  int *dbTag;
  double *data;     
} DoubleData;


class FileDatastore: public FE_Datastore
{
  public:
    FileDatastore(const char *dataBase,
		  Domain &theDomain, 
		  FEM_ObjectBroker &theBroker);    
    
    ~FileDatastore();

    // methods for sending and receiving the data
    int sendMsg(int dbTag, int commitTag, 
		const Message &, 
		ChannelAddress *theAddress =0);    
    int recvMsg(int dbTag, int commitTag, 
		Message &, 
		ChannelAddress *theAddress =0);        
    int recvMsgUnknownSize(int dbTag, int commitTag, 
		Message &, 
		ChannelAddress *theAddress =0);        

    int sendMatrix(int dbTag, int commitTag, 
		   const Matrix &theMatrix, 
		   ChannelAddress *theAddress =0);
    int recvMatrix(int dbTag, int commitTag, 
		   Matrix &theMatrix, 
		   ChannelAddress *theAddress =0);
    
    int sendVector(int dbTag, int commitTag, 
		   const Vector &theVector, 
		   ChannelAddress *theAddress =0);
    int recvVector(int dbTag, int commitTag, 
		   Vector &theVector, 
		   ChannelAddress *theAddress =0);
    
    int sendID(int dbTag, int commitTag,
	       const ID &theID,
	       ChannelAddress *theAddress =0);
    int recvID(int dbTag, int commitTag,
	       ID &theID,
	       ChannelAddress *theAddress =0);

    int createTable(const char *tableName, int numColumns, char *columns[]);
    int insertData(const char *tableName, char *columns[], 
		   int commitTag, const Vector &data);
    int getData(const char *tableName, char *columns[], int commitTag, Vector &data);

    // the commitState method
    int commitState(int commitTag);        
    int restoreState(int commitTag);        // Ladruno #1505, #1577
    
  protected:
    void lastTagLost(void);                 // Ladruno #1577

  private:
    // Private methods
    int resizeInt(int newSize);
    int resizeDouble(int newSize);
    // Ladruno #1505, #1577: from here to writeMark (resetFilePointers returned nothing, openFile had no toWrite)
    int resetFilePointers(void);
    int closeFiles(MAP_FILES &theFiles);
    int openFile(char *fileName, FileDatastoreOutputFile *, int dataSize, bool toWrite);
    int readRecord(FileDatastoreOutputFile *, int dataTag, int stepSize);
    int writeRecord(FileDatastoreOutputFile *, int dataTag, int stepSize);
    int fileFailed(const char *what, const std::string &fileName);
    std::string markName(int number) const;
    int readMark(int number) const;
    int writeMark(bool finished);

    // private attributes
    char *dataBase;
    MAP_FILES theIDFiles;
    MAP_FILES theVectFiles;
    MAP_FILES theMatFiles;
    MAP_FILES_ITERATOR theIDFilesIter;
    MAP_FILES_ITERATOR theVectFilesIter;
    MAP_FILES_ITERATOR theMatFilesIter;

    int lastDomainChangeStamp;
    int currentCommitTag;
    char *data;
    int sizeData;
    
    IntData    theIntData;
    DoubleData theDoubleData;

    int stateTag;           // Ladruno #1577: the number commitState or restoreState is at
    enum {NO_SAVE, SAVE_ASKED, SAVE_BEGUN} saveStage;     // Ladruno #1577
    bool fileError;         // Ladruno #1505: a file failed since commitState or restoreState began
    bool saidTwice, saidNoMark;     // Ladruno #1577: one warning in a restore
    int maxTagSeen;         // Ladruno #1577: the largest database tag in the files this restore opened
    // Ladruno #1577: `where` of the files this restore has read and closed: in a database of an older build it goes to and fro between two numbers
    map<std::string, std::unordered_map<int, STREAM_POSITION_TYPE> > readBefore;

    int currentMaxInt;
    int currentMaxDouble;
};




#endif


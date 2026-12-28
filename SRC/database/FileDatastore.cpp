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
                                                                        
// $Revision: 1.20 $
// $Date: 2007-04-05 01:15:52 $
// $Source: /usr/local/cvs/OpenSees/SRC/database/FileDatastore.cpp,v $
                                                                        
                                                                        
// Written: fmk 
// Created: 10/98
//
// Description: This file contains the class implementation for FileDatastore.
// FileDatastore is a concrete subclas of FE_Datastore. A FileDatastore 
// object is used in the program to store/restore the geometry and state 
// information in a domain at a particular instance in the analysis. The
// information is stored in text files.
//
// What: "@(#) FileDatastore.C, revA"

#include "FileDatastore.h"

#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <bool.h>
#include <iostream>
#include <iomanip>
#include <errno.h>
#include <filesystem>
using std::ios;
using std::setiosflags;


#include <FEM_ObjectBroker.h>
#include <Domain.h>
#include <ID.h>
#include <Vector.h>
#include <Matrix.h>


FileDatastore::FileDatastore(const char *dataBaseName,
			     Domain &theDomain, 
			     FEM_ObjectBroker &theObjBroker) 
  :FE_Datastore(theDomain, theObjBroker), 
   currentCommitTag(-1), data(0), sizeData(0),
   stateTag(0), saveStage(NO_SAVE), fileError(false), saidTwice(false), saidNoMark(false), maxTagSeen(0),
   currentMaxInt(0), currentMaxDouble(0)
{
  dataBase = new char [strlen(dataBaseName)+1];
  strcpy(dataBase, dataBaseName);

  this->resizeDouble(1024);
}

FileDatastore::~FileDatastore() 
{
  this->resetFilePointers();      // before `data`: it writes the headers

  if (dataBase != 0)
    delete [] dataBase;
  
  if (data != 0)
    delete [] data;

  for (theIDFilesIter = theIDFiles.begin(); theIDFilesIter != theIDFiles.end(); theIDFilesIter++)
    delete theIDFilesIter->second;
  for (theMatFilesIter = theMatFiles.begin(); theMatFilesIter != theMatFiles.end(); theMatFilesIter++)
    delete theMatFilesIter->second;
  for (theVectFilesIter = theVectFiles.begin(); theVectFilesIter != theVectFiles.end(); theVectFilesIter++)
    delete theVectFilesIter->second;
}


// Ladruno #1505, #1577. A save is good when every file of it was written and closed without an error. So that a restore can tell, a small
// file <database>.save.<number> says "unfinished" from the first record of the save on and "finished" at its end. A full disk, a refusal
// half way or the end of the process leave the first word, and restoreState refuses the number. A number without the file is a save of an
// older build and is read as before.
static const char SAVE_UNFINISHED[] = "unfinished\n";
static const char SAVE_FINISHED[]   = "finished  \n";     // as long as the other: the word is changed in place

// the size of a file; -1: there is none; -2: it cannot be opened. By a stream and not by std::filesystem, which throws for a name that the
// code page of the system does not have
static STREAM_POSITION_TYPE
sizeOfFile(const std::string &name)
{
  errno = 0;
  std::ifstream file(name.c_str(), ios::in | ios::binary | ios::ate);
  if (file.is_open() == false)
    return errno == ENOENT ? -1 : -2;
  return file.tellg();
}

std::string
FileDatastore::markName(int number) const
{
  return std::string(dataBase) + ".save." + std::to_string(number);
}

// -1: there is no mark; 0: the save was not finished; 1: it was
int
FileDatastore::readMark(int number) const
{
  const std::string name = this->markName(number);
  if (sizeOfFile(name) == -1)
    return -1;
  std::ifstream mark(name.c_str(), ios::in | ios::binary);
  char word[sizeof(SAVE_FINISHED)] = "";
  mark.read(word, sizeof(SAVE_FINISHED) - 1);
  return strcmp(word, SAVE_FINISHED) == 0;
}

int
FileDatastore::writeMark(bool finished)
{
  const std::string name = this->markName(stateTag);
  const bool isNew = (sizeOfFile(name) == -1);
  fstream mark(name.c_str(), isNew ? (ios::out | ios::binary) : (ios::in | ios::out | ios::binary));
  mark.write(finished ? SAVE_FINISHED : SAVE_UNFINISHED, sizeof(SAVE_FINISHED) - 1);
  mark.flush();
  mark.close();
  if (!mark.fail())
    return 0;
  if (isNew)
    remove(name.c_str());                  // half a word would refuse the save of an older build that is still whole
  return this->fileFailed("could not write", name);
}

int
FileDatastore::fileFailed(const char *what, const std::string &fileName)
{
  if (fileError == false)          // the first one is the one to know
    opserr << "ERROR FileDatastore - " << what << " file " << fileName.c_str() << endln;
  fileError = true;
  return -1;
}


int 
FileDatastore::commitState(int commitTag)
{
  fileError = false;
  stateTag = commitTag;
  saveStage = SAVE_ASKED;
  int result = FE_Datastore::commitState(commitTag);

  // the last bytes reach the files here. Not every object looks at what the channel returns: fileError does
  if ((this->resetFilePointers() < 0 || fileError) && result >= 0)
    result = -1;
  if (result >= 0 && this->writeMark(true) < 0)
    result = -1;
  if (result < 0) {
    if (saveStage == SAVE_BEGUN)
      opserr << "ERROR FileDatastore::commitState - save " << commitTag << " of database " << dataBase
             << " is not complete: restore refuses it until that number is saved again\n";
    else
      opserr << "ERROR FileDatastore::commitState - nothing was written for save " << commitTag << " of database " << dataBase << endln;
  }
  saveStage = NO_SAVE;
  return result;
}


int
FileDatastore::restoreState(int commitTag)
{
  this->resetFilePointers();
  if (this->readMark(commitTag) == 0) {
    opserr << "ERROR FileDatastore::restoreState - save " << commitTag << " of database " << dataBase << " was not finished (file "
           << this->markName(commitTag).c_str() << "): it holds a part of a state. Restore another number\n";
    return -1;
  }

  fileError = saidTwice = saidNoMark = false;
  maxTagSeen = 0;
  stateTag = commitTag;
  readBefore.clear();
  int result = FE_Datastore::restoreState(commitTag);
  this->resetFilePointers();
  readBefore.clear();
  // Ladruno #1577: the last tag given is stored once for all the saves, by the process that saved last. It can be below the tags of this one
  this->tagInUse(maxTagSeen);
  if (fileError && result >= 0) {       // an object did not look at what the channel returned
    result = -1;
    this->getDomain()->ladrunoRestoreFailed();
  }
  if (result < 0)
    opserr << "ERROR FileDatastore::restoreState - save " << commitTag << " of database " << dataBase << " could not be restored\n";
  return result;
}


// Ladruno #1577: file 0 is gone or cut, and with it the last tag given. Every file has its largest tag in front, so the largest one of all
// the saves takes its place. With the tags of the restored save alone the next save could give a tag of a third one again, and a restore of
// that one would take the new component for the saved one
void
FileDatastore::lastTagLost(void)
{
  typedef std::filesystem::path Path;     // names are compared as the system has them: another file of the folder can have any name
  try {
    const Path name(dataBase);
    Path fronts[3] = {name.filename(), name.filename(), name.filename()};
    fronts[0] += ".IDs.";
    fronts[1] += ".VECs.";
    fronts[2] += ".MATs.";
    for (const std::filesystem::directory_entry &entry :
	   std::filesystem::directory_iterator(name.has_parent_path() ? name.parent_path() : Path("."))) {
      const Path file = entry.path().filename();
      for (const Path &front : fronts) {
	int largest = 0;
	if (file.native().compare(0, front.native().size(), front.native()) != 0)
	  continue;
	std::ifstream in(entry.path(), ios::in | ios::binary);
	if (in.read((char *)&largest, sizeof(int)))
	  this->tagInUse(largest);
      }
    }
  } catch (const std::exception &) {      // a name that the code page of the system does not have: the tags of the restored save have to do
  }
}


int
FileDatastore::closeFiles(MAP_FILES &theFiles)
{
  int result = 0;
  for (MAP_FILES_ITERATOR iter = theFiles.begin(); iter != theFiles.end(); iter++) {
    FileDatastoreOutputFile *theFileStruct = iter->second;
    fstream *theFile = theFileStruct->theFile;
    if (theFile != 0) {
      if (theFileStruct->toWrite) {
        theFile->flush();                 // see writeRecord
        theFile->seekp(0, ios::beg);
        *(theIntData.dbTag) = theFileStruct->maxDbTag;
        theFile->write(data, sizeof(int));
        theFile->flush();
      }
      theFile->close();
      if (theFileStruct->toWrite && theFile->fail())
        result = this->fileFailed("could not write", theFileStruct->fileName);
      delete theFile;
      theFileStruct->theFile = 0;
      if (theFileStruct->toWrite == false)
	readBefore[theFileStruct->fileName].swap(theFileStruct->where);
      theFileStruct->where.clear();
    }
  }
  return result;
}


int
FileDatastore::resetFilePointers(void) {

  int result = 0;
  if (this->closeFiles(theIDFiles) < 0) result = -1;
  if (this->closeFiles(theMatFiles) < 0) result = -1;
  if (this->closeFiles(theVectFiles) < 0) result = -1;
  currentCommitTag = -1;
  return result;
}


int 
FileDatastore::sendMsg(int dataTag, int commitTag, 
		       const Message &, 
		       ChannelAddress *theAddress)
{
  opserr << "FileDatastore::sendMsg() - not yet implemented\n";
  return -1;
}		       

int 
FileDatastore::recvMsg(int dataTag, int commitTag, 
		       Message &, 
		       ChannelAddress *theAddress)
{
  opserr << "FileDatastore::recvMsg() - not yet implemented\n";
  return -1;
}		       

int 
FileDatastore::recvMsgUnknownSize(int dataTag, int commitTag, 
		       Message &, 
		       ChannelAddress *theAddress)
{
  opserr << "FileDatastore::recvMsgUnknownSize() - not yet implemented\n";
  return -1;
}		       


int 
FileDatastore::sendID(int dataTag, int commitTag, 
		      const ID &theID, 
		      ChannelAddress *theAddress)
{
  if (currentCommitTag != commitTag)
    this->resetFilePointers();

  currentCommitTag = commitTag;
  
  FileDatastoreOutputFile *theFileStruct =0;
  
  //
  // next we see if we already have this file; 
  //  if not we need to create data structure & open it
  //  if we have data structure, need to check file is opened (we close in a commit)
  //

  int idSize = theID.Size();
  int stepSize = (1 + idSize)*sizeof(int);

  theIDFilesIter = theIDFiles.find(idSize); 
  if (theIDFilesIter == theIDFiles.end()) {

    // we first check if we need to resize send buffer
    if (idSize > currentMaxInt) {
      if (this->resizeInt(idSize) < 0) {
	opserr << "FileDatastore::sendID() - failed in resizeInt()\n";
	return -1;
      }
    }

    char *fileName = new char[strlen(dataBase)+28];
    theFileStruct = new FileDatastoreOutputFile;

    if (fileName == 0 || theFileStruct == 0) {
      opserr << "FileDatastore::sendID() - out of memory\n";
      return -1;
    }

    static char intName[23];
    strcpy(fileName, dataBase);
    sprintf(intName,"%d.%d",idSize,commitTag);
    strcat(fileName,".IDs.");
    strcat(fileName,intName);
    
    if (this->openFile(fileName, theFileStruct, stepSize, true) < 0) {
      opserr << "FileDatastore::sendID() - could not open file\n";
      delete [] fileName;
      delete theFileStruct;
      return -1;
    } else
      theIDFiles.insert(MAP_FILES_TYPE(idSize, theFileStruct));
    
    delete [] fileName;
    
  } else {

    theFileStruct = theIDFilesIter->second;
    
    // make sure not close from a last commit
    if (theFileStruct->theFile == 0) {
      
      if (idSize > currentMaxInt) {
	if (this->resizeInt(idSize) < 0) {
	  opserr << "FileDatastore::sendID() - failed in resizeInt()\n";
	  return -1;
	}
      }
      char *fileName = new char[strlen(dataBase)+28];
      static char intName[23];
      strcpy(fileName, dataBase);
      sprintf(intName,"%d.%d",idSize,commitTag);
      strcat(fileName,".IDs.");
      strcat(fileName,intName);
      
      if (this->openFile(fileName, theFileStruct, stepSize, true) < 0) {
	opserr << "FileDatastore::sendID() - could not open file\n";
	delete [] fileName;
	return -1;

      }
      delete [] fileName;
    }
  }

  //
  // we now place the data to be sent into our buffer
  //
  
  *(theIntData.dbTag) = dataTag;
  for (int i=0; i<idSize; i++)
    theIntData.data[i] = theID(i);

  return this->writeRecord(theFileStruct, dataTag, stepSize);
}		       

int 
FileDatastore::recvID(int dataTag, int commitTag, 
		      ID &theID, 
		      ChannelAddress *theAddress)    
{
  if (currentCommitTag != commitTag)
    this->resetFilePointers();

  currentCommitTag = commitTag;
  
  FileDatastoreOutputFile *theFileStruct;
  
  //
  // next we see if we already have this file; 
  //  if not we need to create data structure & open it
  //  if we have data structure, need to check file is opened (we close in a commit)
  //

  int idSize = theID.Size();
  int stepSize = (1 + idSize)*sizeof(int);

  theIDFilesIter = theIDFiles.find(idSize); 
  if (theIDFilesIter == theIDFiles.end()) {

    // we first check if we need to resize recv buffer
    if (idSize > currentMaxInt) {
      if (this->resizeInt(idSize) < 0) {
	opserr << "FileDatastore::recvID() - failed in resizeInt()\n";
	return -1;
      }
    }

    char *fileName = new char[strlen(dataBase)+28];
    theFileStruct = new FileDatastoreOutputFile;

    if (fileName == 0 || theFileStruct == 0) {
      opserr << "FileDatastore::recvID() - out of memory\n";
      return -1;
    }

    static char intName[23];
    strcpy(fileName, dataBase);
    sprintf(intName,"%d.%d",idSize,commitTag);
    strcat(fileName,".IDs.");
    strcat(fileName,intName);
    
    if (this->openFile(fileName, theFileStruct, stepSize, false) < 0) {
      opserr << "FileDatastore::recvID() - failed: file " << fileName << " is missing or damaged\n";
      delete [] fileName;
      delete theFileStruct;
      return -1;
    } else
      theIDFiles.insert(MAP_FILES_TYPE(idSize, theFileStruct));

    delete [] fileName;
  } else {

    theFileStruct = theIDFilesIter->second;

    // make sure not close from a last commit
    if (theFileStruct->theFile == 0) {

      if (idSize > currentMaxInt) {
	if (this->resizeInt(idSize) < 0) {
	  opserr << "FileDatastore::recvID() - failed in resizeInt()\n";
	  return -1;
	}
      }
      char *fileName = new char[strlen(dataBase)+28];
      static char intName[23];
      strcpy(fileName, dataBase);
      sprintf(intName,"%d.%d",idSize,commitTag);
      strcat(fileName,".IDs.");
      strcat(fileName,intName);
      
      if (this->openFile(fileName, theFileStruct, stepSize, false) < 0) {
	opserr << "FileDatastore::recvID() - failed: file " << fileName << " is missing or damaged\n";
	delete [] fileName;
	return -1;
      }
      delete [] fileName;
    } 
  }

  if (this->readRecord(theFileStruct, dataTag, stepSize) < 0) {
    opserr << "FileDatastore::recvID() - failed: record " << dataTag << " of file " << theFileStruct->fileName.c_str() << endln;
    return -1;
  }

  //opserr << "READ: " << dataTag << " " << pos << endln;

  // we now place the received data into the ID 
  for (int i=0; i<idSize; i++)
    theID(i) = theIntData.data[i];

  return 0;
}		       




int 
FileDatastore::sendMatrix(int dataTag, int commitTag, 
		      const Matrix &theMatrix, 
		      ChannelAddress *theAddress)
{

  if (currentCommitTag != commitTag)
    this->resetFilePointers();

  currentCommitTag = commitTag;
  
  FileDatastoreOutputFile *theFileStruct;
  
  //
  // next we see if we already have this file; 
  //  if not we need to create data structure & open it
  //  if we have data structure, need to check file is opened (we close in a commit)
  //

  // we first ensure that the Matrix is not too big
  int noMatCols= theMatrix.noCols();
  int noMatRows = theMatrix.noRows();
  int matSize = noMatRows * noMatCols;;
  int stepSize = sizeof(int) + matSize*sizeof(double);

  theMatFilesIter = theMatFiles.find(matSize); 
  if (theMatFilesIter == theMatFiles.end()) {

    // we first check if we need to resize send buffer
    if (matSize > currentMaxDouble) {
      if (this->resizeDouble(matSize) < 0) {
	opserr << "FileDatastore::sendMatrix() - failed in resizeInt()\n";
	return -1;
      }
    }

    char *fileName = new char[strlen(dataBase)+28];
    theFileStruct = new FileDatastoreOutputFile;

    if (fileName == 0 || theFileStruct == 0) {
      opserr << "FileDatastore::sendMatrix() - out of memory\n";
      return -1;
    }

    static char intName[23];
    strcpy(fileName, dataBase);
    sprintf(intName,"%d.%d",matSize,commitTag);
    strcat(fileName,".MATs.");
    strcat(fileName,intName);
    
    if (this->openFile(fileName, theFileStruct, stepSize, true) < 0) {
      opserr << "FileDatastore::sendMatrix() - could not open file\n";
      delete [] fileName;
      delete theFileStruct;
      return -1;
    } else
      theMatFiles.insert(MAP_FILES_TYPE(matSize, theFileStruct));

    delete [] fileName;
    
  } else {

    theFileStruct = theMatFilesIter->second;

    // make sure not close from a last commit
    if (theFileStruct->theFile == 0) {

      if (matSize > currentMaxDouble) {
	if (this->resizeDouble(matSize) < 0) {
	  opserr << "FileDatastore::sendMatrix() - failed in resizeInt()\n";
	  return -1;
	}
      }
      char *fileName = new char[strlen(dataBase)+28];
      static char intName[23];
      strcpy(fileName, dataBase);
      sprintf(intName,"%d.%d",matSize,commitTag);
      strcat(fileName,".MATs.");
      strcat(fileName,intName);
      
      if (this->openFile(fileName, theFileStruct, stepSize, true) < 0) {
	opserr << "FileDatastore::sendMatrix() - could not open file\n";
	delete [] fileName;
	return -1;
      }

      delete [] fileName;
    }
  }

  //
  // we now place the data to be sent into our buffer
  //

  *(theDoubleData.dbTag) = dataTag;
  int loc=0;
  for (int j=0; j<noMatCols; j++)
    for (int k=0; k < noMatRows; k++) {
      theDoubleData.data[loc] = theMatrix(k,j);
      loc++;
    }

  return this->writeRecord(theFileStruct, dataTag, stepSize);
}		       




int 
FileDatastore::recvMatrix(int dataTag, int commitTag, 
		      Matrix &theMatrix, 
		      ChannelAddress *theAddress)    
{

  if (currentCommitTag != commitTag)
    this->resetFilePointers();

  currentCommitTag = commitTag;

  FileDatastoreOutputFile *theFileStruct;
  
  //
  // next we see if we already have this file; 
  //  if not we need to create data structure & open it
  //  if we have data structure, need to check file is opened (we close in a commit)
  //

  // we first check Matrix not too big
  int noMatCols= theMatrix.noCols();
  int noMatRows = theMatrix.noRows();
  int matSize = noMatRows * noMatCols;;
  int stepSize = sizeof(int) + matSize*sizeof(double);

  theMatFilesIter = theMatFiles.find(matSize); 
  if (theMatFilesIter == theMatFiles.end()) {

    // we first check if we need to resize recv buffer
    if (matSize > currentMaxDouble) {
      if (this->resizeDouble(matSize) < 0) {
	opserr << "FileDatastore::recvMatrix() - failed in resizeDouble()\n";
	return -1;
      }
    }

    char *fileName = new char[strlen(dataBase)+28];
    theFileStruct = new FileDatastoreOutputFile;

    if (fileName == 0 || theFileStruct == 0) {
      opserr << "FileDatastore::recvMatrix() - out of memory\n";
      return -1;
    }

    static char intName[23];
    strcpy(fileName, dataBase);
    sprintf(intName,"%d.%d",matSize,commitTag);
    strcat(fileName,".MATs.");
    strcat(fileName,intName);
    
    if (this->openFile(fileName, theFileStruct, stepSize, false) < 0) {
      opserr << "FileDatastore::recvMatrix() - failed: file " << fileName << " is missing or damaged\n";
      delete [] fileName;
      delete theFileStruct;
      return -1;
    } else
      theMatFiles.insert(MAP_FILES_TYPE(matSize, theFileStruct));

    delete [] fileName;
    
  } else {

    theFileStruct = theMatFilesIter->second;

    // make sure not close from a last commit
    if (theFileStruct->theFile == 0) {

      if (matSize > currentMaxDouble) {
	if (this->resizeDouble(matSize) < 0) {
	  opserr << "FileDatastore::recvMatrix() - failed in resizeInt()\n";
	  return -1;
	}
      }
      char *fileName = new char[strlen(dataBase)+28];
      static char intName[23];
      strcpy(fileName, dataBase);
      sprintf(intName,"%d.%d",matSize,commitTag);
      strcat(fileName,".MATs.");
      strcat(fileName,intName);
      
      if (this->openFile(fileName, theFileStruct, stepSize, false) < 0) {
	opserr << "FileDatastore::recvMatrix() - failed: file " << fileName << " is missing or damaged\n";
	delete [] fileName;
	return -1;
      }

      delete [] fileName;
    } 
  }


  if (this->readRecord(theFileStruct, dataTag, stepSize) < 0) {
    opserr << "FileDatastore::recvMatrix() - failed: record " << dataTag << " of file " << theFileStruct->fileName.c_str() << endln;
    return -1;
  }

  int loc=0;
  for (int j=0; j<noMatCols; j++)
    for (int k=0; k < noMatRows; k++) {
      theMatrix(k,j) = theDoubleData.data[loc];
      loc++;
    }

  return 0;
}		       



int 
FileDatastore::sendVector(int dataTag, int commitTag, 
		      const Vector &theVector, 
		      ChannelAddress *theAddress)
{

  if (currentCommitTag != commitTag)
    this->resetFilePointers();

  currentCommitTag = commitTag;
  
  FileDatastoreOutputFile *theFileStruct;
  
  //
  // next we see if we already have this file; 
  //  if not we need to create data structure & open it
  //  if we have data structure, need to check file is opened (we close in a commit)
  //

  // we first ensure that the Matrix is not too big
  int vectSize = theVector.Size();
  int stepSize = sizeof(int) + vectSize*sizeof(double);

  theVectFilesIter = theVectFiles.find(vectSize); 
  if (theVectFilesIter == theVectFiles.end()) {

    // we first check if we need to resize send buffer
    if (vectSize > currentMaxDouble) {
      if (this->resizeDouble(vectSize) < 0) {
	opserr << "FileDatastore::sendVector() - failed in resizeInt()\n";
	return -1;
      }
    }

    char *fileName = new char[strlen(dataBase)+28];
    theFileStruct = new FileDatastoreOutputFile;

    if (fileName == 0 || theFileStruct == 0) {
      opserr << "FileDatastore::sendVector() - out of memory\n";
      return -1;
    }

    static char intName[23];
    strcpy(fileName, dataBase);
    sprintf(intName,"%d.%d",vectSize,commitTag);
    strcat(fileName,".VECs.");
    strcat(fileName,intName);
    
    if (this->openFile(fileName, theFileStruct, stepSize, true) < 0) {
      opserr << "FileDatastore::sendVector() - could not open file\n";
      delete [] fileName;
      delete theFileStruct;
      return -1;
    } else
      theVectFiles.insert(MAP_FILES_TYPE(vectSize, theFileStruct));

    delete [] fileName;
    
  } else {

    theFileStruct = theVectFilesIter->second;

    // make sure not close from a last commit
    if (theFileStruct->theFile == 0) {

      if (vectSize > currentMaxDouble) {
	if (this->resizeDouble(vectSize) < 0) {
	  opserr << "FileDatastore::sendVector() - failed in resizeInt()\n";
	  return -1;
	}
      }
      char *fileName = new char[strlen(dataBase)+28];
      static char intName[23];
      strcpy(fileName, dataBase);
      sprintf(intName,"%d.%d",vectSize,commitTag);
      strcat(fileName,".VECs.");
      strcat(fileName,intName);
      
      if (this->openFile(fileName, theFileStruct, stepSize, true) < 0) {
	opserr << "FileDatastore::sendVector() - could not open file\n";
	delete [] fileName;
	return -1;
      }

      delete [] fileName;
    }
  }

  //
  // we now place the data to be sent into our buffer
  //

  *(theDoubleData.dbTag) = dataTag;
  for (int i=0; i<vectSize; i++)
    theDoubleData.data[i] = theVector(i);

  return this->writeRecord(theFileStruct, dataTag, stepSize);
}		       

int 
FileDatastore::recvVector(int dataTag, int commitTag, 
		      Vector &theVector, 
		      ChannelAddress *theAddress)    
{

  if (currentCommitTag != commitTag)
    this->resetFilePointers();

  currentCommitTag = commitTag;

  FileDatastoreOutputFile *theFileStruct;
  
  //
  // next we see if we already have this file; 
  //  if not we need to create data structure & open it
  //  if we have data structure, need to check file is opened (we close in a commit)
  //

  // we first check Vector not too big
  int vectSize = theVector.Size();
  int stepSize = sizeof(int) + vectSize*sizeof(double);

  theVectFilesIter = theVectFiles.find(vectSize); 
  if (theVectFilesIter == theVectFiles.end()) {

    // we first check if we need to resize recv buffer
    if (vectSize > currentMaxDouble) {
      if (this->resizeDouble(vectSize) < 0) {
	opserr << "FileDatastore::recvVectrix() - failed in resizeDouble()\n";
	return -1;
      }
    }

    char *fileName = new char[strlen(dataBase)+28];
    theFileStruct = new FileDatastoreOutputFile;

    if (fileName == 0 || theFileStruct == 0) {
      opserr << "FileDatastore::recvVectrix() - out of memory\n";
      return -1;
    }

    static char intName[23];
    strcpy(fileName, dataBase);
    sprintf(intName,"%d.%d",vectSize,commitTag);
    strcat(fileName,".VECs.");
    strcat(fileName,intName);
    
    if (this->openFile(fileName, theFileStruct, stepSize, false) < 0) {
      opserr << "FileDatastore::recvVector() - failed: file " << fileName << " is missing or damaged\n";
      delete [] fileName;
      delete theFileStruct;
      return -1;
    } else
      theVectFiles.insert(MAP_FILES_TYPE(vectSize, theFileStruct));

    delete [] fileName;
    
  } else {

    theFileStruct = theVectFilesIter->second;

    // make sure not close from a last commit
    if (theFileStruct->theFile == 0) {

      if (vectSize > currentMaxDouble) {
	if (this->resizeDouble(vectSize) < 0) {
	  opserr << "FileDatastore::recvVectrix() - failed in resizeInt()\n";
	  return -1;
	}
      }
      char *fileName = new char[strlen(dataBase)+28];
      static char intName[23];
      strcpy(fileName, dataBase);
      sprintf(intName,"%d.%d",vectSize,commitTag);
      strcat(fileName,".VECs.");
      strcat(fileName,intName);
      
      if (this->openFile(fileName, theFileStruct, stepSize, false) < 0) {
	opserr << "FileDatastore::recvVector() - failed: file " << fileName << " is missing or damaged\n";
	delete [] fileName;
	return -1;
      }

      delete [] fileName;
    } 
  }

  if (this->readRecord(theFileStruct, dataTag, stepSize) < 0) {
    opserr << "FileDatastore::recvVector() - failed: record " << dataTag << " of file " << theFileStruct->fileName.c_str() << endln;
    return -1;
  }

  for (int i=0; i<vectSize; i++)
    theVector(i) = theDoubleData.data[i];

  return 0;
}		       


#include <fstream>
using std::ofstream;
using std::cerr;


int 
FileDatastore::createTable(const char *tableName, int numColumns, char *columns[])
{
  // open the file
  int res = 0;
  char *fileName = new char[strlen(tableName) + strlen(dataBase) + 10];
  if (fileName == 0) {
    opserr << "FileDatastore::insertData - out of memory; failed to open file: " << fileName << endln;
    return -1;
  }

  strcpy(fileName, dataBase);    
  strcat(fileName,".");
  strcat(fileName, tableName);

  ofstream table;
  table.open(fileName, ios::out | ios::trunc); 

  if (table.bad() == true || table.is_open() == false) {
    opserr << "FileDatastore::insertData - failed to open file: " << fileName << endln;
    delete [] fileName;
    res = -1;
    
  } 

  // write the data
  for (int i=0; i<numColumns; i++) {
    table << columns[i] << "\t"; 
  }
  table << "\n";
  table.close();

  delete [] fileName;

  return res;
}

int 
FileDatastore::insertData(const char *tableName, char *columns[], 
			  int commitTag, const Vector &data)
{
  // open the file
  char *fileName = new char[strlen(tableName) + strlen(dataBase) + 10];
  if (fileName == 0) {
    opserr << "FileDatastore::insertData - out of memory; failed to open file: " << fileName << endln;
    return -1;
  }

  strcpy(fileName, dataBase);    
  strcat(fileName,".");
  strcat(fileName, tableName);

  ofstream table;
  table.open(fileName, ios::app); 
  if (table.bad() == true || table.is_open() == false) {
    opserr << "FileDatastore::insertData - failed to open file: " << fileName << endln;
    delete [] fileName;
    return -1;
  }

  table << setiosflags(ios::scientific);
  table << std::setprecision(16);

  // write the data
  for (int i=0; i<data.Size(); i++) {
    table << data(i) << "\t";
  }
  
  table << "\n";
  table.close();

  delete [] fileName;
  return 0;
}


int 
FileDatastore::getData(const char *tableName, char *columns[], int commitTag, Vector &data)
{
  return 0;
}



/*******************************************************************
 *              MISC METHODS & FUNCTIONS FOR OPENING THE FILE      *
 *******************************************************************/

int
FileDatastore::openFile(char *fileName, FileDatastoreOutputFile *theFileStruct, int dataSize, bool toWrite)
{
  theFileStruct->theFile = 0;
  theFileStruct->fileName = fileName;
  theFileStruct->toWrite = toWrite;
  theFileStruct->where.clear();

  const STREAM_POSITION_TYPE size = sizeOfFile(fileName);
  const bool isThere = (size != -1);
  if (isThere == false && toWrite == false)
    return -1;                                // no such record; the caller says so. No error of the save: an object may ask for a record
                                              // that an older build did not write (LadrunoSANISAND::recvSelf)
  if (size == -2)
    return this->fileFailed("could not open", fileName);

  // a save that did not finish can end in the middle of a record: the next save of that number drops the piece
  if (isThere && toWrite) {
    const STREAM_POSITION_TYPE piece = size < (int)sizeof(int) ? size : (size - (int)sizeof(int)) % dataSize;
    try {
      if (piece != 0)
	std::filesystem::resize_file(fileName, size - piece);
    } catch (const std::exception &) {
      return this->fileFailed("could not write", fileName);
    }
  }

  fstream *res = new fstream();
  if (toWrite == false)
    res->open(fileName, ios::in | ios::binary);
  else if (isThere)
    res->open(fileName, ios::in | ios::out | ios::binary);
  else
    res->open(fileName, ios::in | ios::out | ios::trunc | ios::binary);

  if (res->is_open() == false) {
    delete res;
    return this->fileFailed("could not open", fileName);
  }

  res->seekg(0, ios::end);
  STREAM_POSITION_TYPE fileEnd = res->tellg();
  int maxDataTag = -1;
  if (toWrite)
    readBefore.clear();
  const map<std::string, std::unordered_map<int, STREAM_POSITION_TYPE> >::iterator before = readBefore.find(fileName);

  if (fileEnd == 0 && toWrite) {
    *(theIntData.dbTag) = 0;
    res->write(data, sizeof(int));
    fileEnd = sizeof(int);
  } else if (before != readBefore.end())
    theFileStruct->where.swap(before->second);
  else {
    int header = 0;
    bool twice = false, newList = false;
    if (toWrite == false && fileEnd >= (int)sizeof(int)) {
      res->seekg(0, ios::beg);
      res->read((char *)&header, sizeof(int));
    } else
      res->seekg(sizeof(int), ios::beg);
    STREAM_POSITION_TYPE pos = sizeof(int);
    for ( ; pos + dataSize <= fileEnd && res->read(data, dataSize); pos += dataSize) {
      const int dataTag = *(theIntData.dbTag);
      // Ladruno #1577: a build before it left a wrong header behind a save that did not finish, and the next save wrote its records behind
      // the old ones. Of a record that is there twice the first one counts, as it did in that build, for reading and for writing
      if (theFileStruct->where.insert(std::make_pair(dataTag, pos)).second == false)
	twice = true;
      if (dataTag > maxDataTag)
	maxDataTag = dataTag;
      if (dataTag < 0)
	newList = true;
      if (abs(dataTag) > maxTagSeen)
	maxTagSeen = abs(dataTag);
    }
    if (!*res) {
      delete res;
      return this->fileFailed("could not read", fileName);
    }

    if (toWrite == false) {
      const int fileTag = currentCommitTag;     // the number in the name of the file
      const int mark = this->readMark(fileTag);

      // Ladruno #1505: a file is the header and whole records, and no record is above the header. In a database of an older build a save has
      // lists in the files of another number, and there a later save that did not finish leaves a piece behind them. It does no harm: a list
      // that is missing is refused by the one that asks for it. The same for file 0 without a save 0: it has the last tag given and nothing
      // of a state, and lastTagLost finds the tag again.
      const bool ofOther = (fileTag != stateTag && mark <= 0);
      if (ofOther == false && (pos != fileEnd || header > (maxDataTag > 0 ? maxDataTag : 0))) {
	delete res;
	return this->fileFailed("a piece is missing at the end of", fileName);
      }

      if (twice && mark < 0 && saidTwice == false) {
	saidTwice = true;
	opserr << "WARNING FileDatastore::restoreState - file " << fileName << " has a record twice: an older build saved over a save " << fileTag
	       << " that was not finished. If save " << fileTag << " was written only once after that, the state restored now can be wrong\n";
      }
      if (newList && mark < 0 && fileTag == stateTag && saidNoMark == false) {
	saidNoMark = true;
	opserr << "WARNING FileDatastore::restoreState - file " << this->markName(fileTag).c_str() << " is missing: it says whether save " << fileTag
	       << " was finished, so the state restored now can be a part of one\n";
      }
    }
  }

  theFileStruct->theFile = res;
  theFileStruct->fileEnd = fileEnd;
  theFileStruct->maxDbTag = maxDataTag;
  theFileStruct->next = -1;

  return 0;
}


// the record of dataTag into data
int
FileDatastore::readRecord(FileDatastoreOutputFile *theFileStruct, int dataTag, int stepSize)
{
  std::unordered_map<int, STREAM_POSITION_TYPE>::const_iterator it = theFileStruct->where.find(dataTag);
  if (it == theFileStruct->where.end())
    return -1;
  fstream *theStream = theFileStruct->theFile;
  if (theFileStruct->toWrite || it->second != theFileStruct->next)     // a seek has to stand between a write and a read
    theStream->seekg(it->second, ios::beg);
  if (!theStream->read(data, stepSize))
    return this->fileFailed("could not read", theFileStruct->fileName);
  theFileStruct->next = theFileStruct->toWrite ? -1 : it->second + stepSize;
  return 0;
}


// data to the record of dataTag, at the end of the file if it is new
int
FileDatastore::writeRecord(FileDatastoreOutputFile *theFileStruct, int dataTag, int stepSize)
{
  if (saveStage == SAVE_ASKED) {
    if (this->writeMark(false) < 0)
      return -1;
    saveStage = SAVE_BEGUN;
  }
  const STREAM_POSITION_TYPE pos = theFileStruct->where.insert(std::make_pair(dataTag, theFileStruct->fileEnd)).first->second;
  fstream *theStream = theFileStruct->theFile;
  if (pos != theFileStruct->next) {
    theStream->flush();             // seekp and close of the MSVC library lose the error of a write that fails in them; flush keeps it
    theStream->seekp(pos, ios::beg);
  }
  if (!theStream->write(data, stepSize))
    return this->fileFailed("could not write", theFileStruct->fileName);
  theFileStruct->next = pos + stepSize;
  if (pos == theFileStruct->fileEnd)
    theFileStruct->fileEnd += stepSize;
  if (theFileStruct->maxDbTag < dataTag)
    theFileStruct->maxDbTag = dataTag;
  return 0;
}

int 
FileDatastore::resizeInt(int newSize) {
  int sizeOfChar = sizeof(char);
  int sizeOfInt = sizeof(int);
  int sizeOfDouble = sizeof(double);  
  newSize = (newSize+1)*sizeOfInt/sizeOfChar;

  if (newSize < sizeData)
    return 0; // already big enough

  if (newSize <= 0) {
    opserr << "FileDatastore::resizeInt(int newSize) - invalidSize " << newSize << endln;
    return -1; // invalid size
  }

  if (data != 0)
    delete [] data;

  data = new char[newSize];
  if (data == 0) {
    opserr << "FileDatastore::resizeInt(int newSize) - out of memory for size: " << newSize << endln;
    return -1;
  }

  sizeData = newSize;

  currentMaxInt = (sizeData/sizeOfChar-sizeOfInt)/sizeOfInt;
  currentMaxDouble = (sizeData/sizeOfChar-sizeOfInt)/sizeOfDouble;  
  char *dataPtr = &data[sizeof(int)];
  theIntData.dbTag = (int *)data;
  theIntData.data = (int *)dataPtr;
  theDoubleData.dbTag = (int *)data;
  theDoubleData.data = (double *)dataPtr;

  return 0;
}

int
FileDatastore::resizeDouble(int newSize) {
  int sizeOfChar = sizeof(char);
  int sizeOfInt = sizeof(int);
  int sizeOfDouble = sizeof(double);  
  newSize = (newSize*sizeOfDouble+sizeOfInt)/sizeOfChar;

  if (newSize < sizeData)
    return 0; // already big enough

  if (newSize <= 0) {
    opserr << "FileDatastore::resizeInt(int newSize) - invalidSize " << newSize << endln;
    return -1; // invalid size
  }

  if (data != 0)
    delete [] data;

  data = new char[newSize];
  if (data == 0) {
    opserr << "FileDatastore::resizeInt(int newSize) - out of memory for size: " << newSize << endln;
    return -1;
  }

  sizeData = newSize;

  currentMaxInt = (sizeOfChar*sizeData-sizeOfInt)/sizeOfInt;
  currentMaxDouble = (sizeOfChar*sizeData-sizeOfInt)/sizeOfDouble;  
  char *dataPtr = &data[sizeof(int)];
  theIntData.dbTag = (int *)data;
  theIntData.data = (int *)(dataPtr);
  theDoubleData.dbTag = (int *)data;
  theDoubleData.data = (double *)(dataPtr);
  return 0;
}

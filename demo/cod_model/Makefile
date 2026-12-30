#-------------------------------------------------------------------------------
# executable name
FILE = iebt_fish_model.cpp
TARGET = $(patsubst %.cpp, %.exec, $(FILE)) 

# files
SRCFILES := $(FILE)
HEADERS := $(wildcard *.h) $(wildcard ../../src/*.tpp) $(wildcard ../../include/*.h) 
LIBPSPM := ../../lib/libpspm.a
# ------------------------------------------------------------------------------

# paths
# include and lib dirs
INC_PATH := -I../../include 
LIB_PATH := -L../../lib 

# flags
CPPFLAGS = -O3 -g -pg -std=c++17 -Wno-sign-compare -Wno-unused-variable -Wno-unused-but-set-variable
LDFLAGS =  -g -pg

# libs
LIBS = -lpspm

# files
OBJECTS = $(patsubst %.cpp, %.o, $(SRCFILES))


all: $(TARGET)	

# relink if the library has been rebuilt
$(TARGET): $(OBJECTS) $(LIBPSPM)
	g++ $(LDFLAGS) -o $(TARGET) $(LIB_PATH) $(OBJECTS) $(LIBS) 

$(OBJECTS): %.o : %.cpp $(HEADERS)
	g++ -c $(CPPFLAGS) $(INC_PATH) $< -o $@ 

clean:
	rm -f *.o *.exec gmon.out 

dataclean:	
	rm -f *.txt
	
re: clean all

.PHONY: all clean dataclean re

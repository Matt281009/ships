CC      = g++
CFLAGS  = -O2 -Wall -Wextra
LDFLAGS = -lm

TARGET = tanker_counter
SRCS   = main.cpp lodepng.c

all: $(TARGET)

$(TARGET): $(SRCS)
 $(CC) $(CFLAGS) -o $(TARGET) $(SRCS) $(LDFLAGS)

run: $(TARGET)
 ./$(TARGET) data.png result.png

clean:
 rm -f $(TARGET) result.png

.PHONY: all run clean

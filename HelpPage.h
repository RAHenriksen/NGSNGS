#ifndef HELPPAGE_H
#define HELPPAGE_H
#include <cstdio>
// -h or -v
int HelpPage(FILE *fp);

int AmpliconHelpPage(FILE *fp);

// print "Error: <message>" and exit(1); printf-style
[[noreturn]] void die(const char *fmt,...) __attribute__((format(printf,1,2)));

// print "Warning: <message>" and continue; printf-style
void warn(const char *fmt,...) __attribute__((format(printf,1,2)));

float myatof(char *str);

void Sizebreak(char *str);

#endif

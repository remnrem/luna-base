#ifndef LUNA_ONLINE_SENDDATA_H
#define LUNA_ONLINE_SENDDATA_H

namespace luna_online {

bool has_lsl();
int senddata(int argc, char **argv);
int scan_inlets(int argc, char **argv);
int read_inlet(int argc, char **argv);

}

#endif

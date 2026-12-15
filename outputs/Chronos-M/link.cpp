// Uniform sky grid for fast searches across detector boundaries.
// Input per peak: tangent-plane x,y (arcsec), response, detector, x,y, variable flag.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
struct Star { float x,y,response,chip,px,py,variable; };
static_assert(sizeof(Star)==28,"Unexpected padding");
constexpr int side=800;
constexpr float cell=6.0;
int bin(float x) { return int(floor(x/cell))+side/2; }
struct Frame {
    double time;
    vector<Star> list;
    vector<int> head, next;
    void read(ifstream &in) {
        int length=0;
        in.read(reinterpret_cast<char*>(&time),sizeof(time));
        in.read(reinterpret_cast<char*>(&length),sizeof(length));
        if (!in || length<0 || length>2000000) throw runtime_error("invalid frame");
        list.resize(length);
        in.read(reinterpret_cast<char*>(list.data()),length*sizeof(Star));
        if (!in) throw runtime_error("truncated peak list");
        head.assign(side*side,-1);
        next.resize(length);
        for(int i=0;i<length;i++){
            int x=bin(list[i].x), y=bin(list[i].y);
            if(x<0 || x>=side || y<0 || y>=side) throw runtime_error("outside D1 grid");
            int h=y*side+x;
            next[i]=head[h];
            head[h]=i;
        }
    }
    int nearest(float x,float y) const {
        float best=1.0;
        int found=-1;
        for(int iy=max(0,bin(y-1));iy<=min(side-1,bin(y+1));iy++)
            for(int ix=max(0,bin(x-1));ix<=min(side-1,bin(x+1));ix++)
                for(int i=head[iy*side+ix];i>=0;i=next[i]){
                    float dx=list[i].x-x,dy=list[i].y-y,dist=dx*dx+dy*dy;
                    if(dist<best){best=dist;found=i;}
                }
        return found;
    }
};

int main(int argc,char *argv[]){
    bool stripe=argc==4 && string(argv[3])=="stripe82";
    if(argc!=3 && !stripe)return 2;
    ifstream in(argv[1],ios::binary);
    ofstream out(argv[2]);
    int n=0;
    in.read(reinterpret_cast<char*>(&n),sizeof(n));
    if(!in || (stripe ? n!=5 : n<6) || n>128 || !out)return 3;
    vector<Frame> frames(n);
    for(auto &frame:frames)frame.read(in);
    long long attempts=0;
    // Dense ZTF runs: avoid emitting sub-arcs that cannot pass the final hit cut.
    int required=stripe ? 5 : (n>64 ? int(ceil(.62*n)) : 6);
    const int gap=stripe ? 4 : 5;
    // Every track with six detections has endpoints at least five indices apart.
    for(int left=0;left<n-gap;left++){
        const Frame &a=frames[left];
        for(int right=left+gap;right<n;right++){
            const Frame &b=frames[right];
            if(right-left+1<required){
                cout<<left<<" "<<right<<" "<<attempts<<endl;
                continue;
            }
            double duration=b.time-a.time;
            if(duration<=0)return 4;
            float reach=(stripe ? 180 : 95)*duration;
            array<double,128> fraction{};
            for(int j=left+1;j<right;j++)fraction[j]=(frames[j].time-a.time)/duration;
            for(int i=0;i<int(a.list.size());i++){
                const auto &s=a.list[i];
                if(!s.variable)continue;
                for(int by=max(0,bin(s.y-reach));by<=min(side-1,bin(s.y+reach));by++){
                    for(int bx=max(0,bin(s.x-reach));bx<=min(side-1,bin(s.x+reach));bx++){
                        for(int k=b.head[by*side+bx];k>=0;k=b.next[k]){
                            const auto &e=b.list[k];
                            if(!e.variable)continue;
                            float dx=e.x-s.x,dy=e.y-s.y,d2=dx*dx+dy*dy;
                            if(d2>reach*reach || d2<.49*duration*duration)continue;
                            attempts++;
                            int count=2, clean=2;
                            array<int,128> hits;
                            hits[left]=i;
                            hits[right]=k;
                            for(int j=left+1;j<right;j++){
                                int m=frames[j].nearest(s.x+dx*fraction[j],s.y+dy*fraction[j]);
                                hits[j]=m;
                                if(m>=0){count++;clean+=int(frames[j].list[m].variable);}
                                if(count+right-j-1<required || clean+right-j-1<4)break;
                            }
                            if(count<required || clean<4)continue;
                            out<<left<<' '<<right;
                            for(int j=left;j<=right;j++)out<<' '<<hits[j];
                            out<<'\n';
                        }
                    }
                }
            }
            cout<<left<<" "<<right<<" "<<attempts<<endl;
        }
    }
    out.flush();
    return out ? 0 : 5;
}

-- Validation only. 5 x 2 north-first ASCII cells with 10 m spacing.
-- Run SQLite CLI in this directory. No files or databases are modified.
.bail on
.mode csv
.separator " "
CREATE TABLE p(a real,b real,c real,d real,e real);
CREATE TABLE z(a real,b real,c real,d real,e real);
CREATE TABLE m(a integer,b integer,c integer,d integer,e integer);
.import --skip 6 previous.asc p
.import --skip 6 current.asc z
.import --skip 6 boundary.asc m
.separator ","
CREATE TABLE levels(level_m REAL);
.import --skip 1 levels.csv levels
CREATE VIEW cells AS
SELECT p.a AS old,z.a AS bed,m.a AS selected FROM p JOIN z ON z.rowid=p.rowid JOIN m ON m.rowid=p.rowid
UNION ALL
SELECT p.b AS old,z.b AS bed,m.b AS selected FROM p JOIN z ON z.rowid=p.rowid JOIN m ON m.rowid=p.rowid
UNION ALL
SELECT p.c AS old,z.c AS bed,m.c AS selected FROM p JOIN z ON z.rowid=p.rowid JOIN m ON m.rowid=p.rowid
UNION ALL
SELECT p.d AS old,z.d AS bed,m.d AS selected FROM p JOIN z ON z.rowid=p.rowid JOIN m ON m.rowid=p.rowid
UNION ALL
SELECT p.e AS old,z.e AS bed,m.e AS selected FROM p JOIN z ON z.rowid=p.rowid JOIN m ON m.rowid=p.rowid;
CREATE VIEW valid AS SELECT * FROM cells WHERE selected=1 AND bed<>-9999 AND old<>-9999;
.headers on
SELECT level_m,SUM(CASE WHEN level_m>bed THEN 100 ELSE 0 END) AS water_area_m2,SUM(max(0,level_m-bed)*100) AS volume_m3 FROM levels CROSS JOIN valid GROUP BY level_m ORDER BY level_m;
SELECT COUNT(*) AS cells, SUM(max(0,bed-old)*100) AS deposition_m3, SUM(max(0,old-bed)*100) AS erosion_m3, SUM((bed-old)*100) AS net_m3 FROM valid;

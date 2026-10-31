#!/usr/bin/env python3
"""Guard source archive and dependency admission for the native build."""
import io
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest import mock

import build_svzerod_native_interface as build


class BuildAdmissionTests(unittest.TestCase):
    def test_source_tree_must_match_pinned_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source';(source/'src').mkdir(parents=True)
            file=source/'src/model.cpp';file.write_bytes(b'original')
            archive=root/'source.tar.gz'
            with tarfile.open(archive,'w:gz') as tar:
                info=tarfile.TarInfo(build.PREFIX+'src/model.cpp');info.size=8
                tar.addfile(info,io.BytesIO(b'original'))
            with mock.patch.object(build,'ARCHIVE_SHA256',build.digest(archive)),mock.patch.object(build,'FILES',['src/model.cpp']):
                self.assertEqual(len(build.source_manifest(archive,source)),1)
                file.write_bytes(b'modified')
                with self.assertRaises(ValueError):build.source_manifest(archive,source)
                file.write_bytes(b'original');(source/'src/extra.h').write_text('extra')
                with self.assertRaises(ValueError):build.source_manifest(archive,source)
            with self.assertRaises(ValueError):build.source_manifest(archive,source)

    def test_eigen_version_and_symlinks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);macros=root/'Eigen/src/Core/util/Macros.h';macros.parent.mkdir(parents=True)
            macros.write_text('#define EIGEN_WORLD_VERSION 3\n#define EIGEN_MAJOR_VERSION 4\n#define EIGEN_MINOR_VERSION 0\n')
            self.assertEqual(len(build.dependency_manifest(root)),1)
            link=root/'link';link.symlink_to(macros)
            with self.assertRaises(ValueError):build.dependency_manifest(root)
            link.unlink();macros.write_text('#define EIGEN_WORLD_VERSION 3\n')
            with self.assertRaises(ValueError):build.dependency_manifest(root)


if __name__=='__main__':unittest.main()

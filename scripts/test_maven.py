"""Exercise the bootstrap retry policy offline."""

import unittest
from unittest.mock import call, patch
from urllib.error import HTTPError

import maven


def failure(code, retry=None):
    headers = {} if retry is None else {"Retry-After": retry}
    return HTTPError("https://example.invalid/", code, "test", headers, None)


class MavenDownloadTest(unittest.TestCase):
    def run_download(self, outcomes, delays, expected=None):
        with (
            patch.object(
                maven.urllib.request, "urlretrieve", side_effect=outcomes
            ) as get,
            patch.object(maven.time, "sleep") as sleep,
            patch.object(maven.sys, "stderr"),
        ):
            if expected:
                with self.assertRaises(HTTPError) as raised:
                    maven.download("archive")
                self.assertIs(raised.exception, expected)
            else:
                maven.download("archive")
            self.assertEqual(
                get.call_args_list,
                [
                    call(url, "archive")
                    for url in ([maven.central] * 3 + [maven.fallback])[: len(outcomes)]
                ],
            )
            self.assertEqual(sleep.call_args_list, [call(t) for t in delays])

    def test_eventual_success(self):
        self.run_download([None], [])
        self.run_download(
            [failure(429, "8"), failure(502), failure(503), None], [8, 10, 20]
        )

    def test_central_throttling(self):
        self.run_download([failure(429) for _ in range(3)] + [None], [5, 10, 20])

    def test_exhaustion(self):
        errors = [failure(504) for _ in range(4)]
        self.run_download(errors, [5, 10, 20], errors[-1])

    def test_permanent_and_deferred(self):
        for error in [
            failure(404),
            failure(429, "121"),
            failure(429, "invalid"),
            failure(503, "Fri, 27 Dec 2030 12:00:00 GMT"),
        ]:
            self.run_download([error], [], error)


if __name__ == "__main__":
    unittest.main()

import json

from channels.generic.websocket import WebsocketConsumer


class HLAToolConsumer(WebsocketConsumer):
    def connect(self):
        self.accept()

    def disconnect(self, close_code):
        pass

    def receive(self, text_data):
        received = json.loads(text_data)
